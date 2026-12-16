# Dyadic folding and binary subset sums at growing power strides

Let $p=2^L-c$ be prime, where $3\le c<2^{L-1}$ is odd. For every positive $u$ coprime to $L$, every set $I\subseteq\{0,\ldots,L-1\}$, and independent fair bits, one has

~~~math
 \max_z\Pr\left(\sum_{j\in I}\varepsilon_j(2^u)^j=z\pmod p\right)
 \le 2^{-|I|}\left(1+\frac{2^L c^{u-1}}p\right).                       \tag{1}
~~~

Indeed write $uj=Lq_j+r_j$ with $0\le r_j<L$. The $r_j$ are distinct, so $2^{r_j}c^{q_j}$ have distinct two-adic valuations. Every two different subset sums of these integer lifts differ at their least changed valuation. Their total span is less than $2^L c^{u-1}$, giving (1) by counting representatives of one residue. In particular at $p=2^L-3$ and every $u\le L/2$ coprime to $L$, the full list has at least $\exp((\log2-\tfrac12\log3)L-O(1))$ distinct sums. For $u\log c=o(L)$ the largest atom is $p^{-1+o(1)}$. The theorem at each such prime is unconditional. It gives no infinitude assertion for primes of the form $2^L-3$.

## Growing roots and arbitrary divisors

Let $L,J\ge1$ be coprime, let $c$ be odd with $|c|\ge3$, and put

~~~math
 Q=|2^L-c^J|,\qquad R=2^{L/J},\qquad q\mid Q,\quad q\ge3 .
~~~

The result applies to the full odd modulus $Q$ and to every such divisor $q$. For any integers $s,t$ with $sJ+tL=1$, set $y=2^s c^t\bmod q$. The congruence $2^L=c^J$ shows that $y^J=2$ and $y^L=c$. Conversely these two conditions force the displayed value of $y$. All the bases are units modulo $q$.

Let $u\ge1$ be coprime to $L$, $x=y^u$, and $I\subseteq\{0,\ldots,L-1\}$. Write $E_I$ for minus the natural logarithm of the largest atom of the fair binary sum of the $x^j$ at the sites in $I$. For nonempty $I$, write $h=\max_{j\in I}\lfloor uj/L\rfloor-\min_{j\in I}\lfloor uj/L\rfloor$. Then

~~~math
 E_I\ge |I|\log2-\log(Q/q)
      -J\log\left(1+\frac{2R|c|^h}{|R-|c||}\right).                    \tag{2}
~~~

The empty sum has largest atom one. In particular, whenever $|c|\le R/2$ the last loss is at most $J\log(1+4|c|^{u-1})$. The same estimate applies with independently prescribed signs on the weights, because complementing the bits at the negative sites translates the law. Reversal gives the same prefix bounds for $x^{-1}$.

To prove (2), let $\theta=2^{1/J}$ and $O=\mathbb Z[\theta]$. The power basis has degree $J$ by Eisenstein at two (also when $J=1$). Evaluation $\theta\mapsto y\bmod Q$ is onto, and its kernel is exactly $(\theta^L-c)O$. Indeed the absolute norm of $\theta^L-c$ is $Q$, since the conjugates of $\theta^L$ are $R$ times the distinct $J$th roots of unity. Thus the ideal already has the index of the evaluation kernel.

For $v=\sum_{k<J}v_k\theta^k$ use the real coordinates $(2^{k/J}v_k)_{k<J}$. Multiplication by $\theta$ acts as $2^{1/J}$ times a cyclic permutation. Every nonzero vector in the kernel therefore has maximum coordinate magnitude at least $|R-|c||$, by the reverse triangle inequality applied to $(\theta^L-c)v$ and the fact that a nonzero integer vector in these weighted coordinates has maximum magnitude at least one. Here $R\ne |c|$ since $|c|$ is odd.

After a common multiplication by a power of the unit $c$, we can lift the given weights to $w_j=\theta^{r_j}c^{q_j-\min_{i\in I}q_i}$. All subset sums are distinct in $O$. In the coordinate for $k$, indices with $r_j\equiv k\pmod J$ have coefficients of distinct two-adic valuations $(r_j-k)/J$. Any nonzero signed difference has a nonzero coordinate by looking at the least changed valuation in an occupied coordinate.

Each weighted coordinate has total span at most $2R|c|^h$, since $\sum_{0\le r<L,\ r\equiv k\bmod J}2^{r/J}<2R$. Open cubes of side $|R-|c||$ around points in one fiber modulo $Q$ have disjoint interiors. Comparing their total volume with the box obtained by enlarging each coordinate interval by that side bounds the number of points by the last factor of (2) before taking logarithms. A fiber modulo $q$ comprises $Q/q$ residues modulo $Q$. This proves the claim. In dimension one the direct integer interval argument gives the sharper (1).

## Every prefix and the multiplicative order

Write $E_t=E_{\{0,\ldots,t-1\}}$, and $\Delta=\log(Q/q)+J\log(1+4|c|^{u-1})$ when $|c|\le R/2$. If $\Delta=o(L)$ then $\log q=L\log2+o(L)$ and, uniformly for every $1\le t\le L$,

~~~math
                         E_t/t\ge\log2-2\Delta/L.                        \tag{3}
~~~

Indeed $E_L\ge L\log2-\Delta$. Prescribe a largest atom in each of $\lfloor L/t\rfloor$ consecutive blocks and fix all the remaining bits. Their independent choices give one full-word endpoint with probability at least $\exp(-\lfloor L/t\rfloor E_t)2^{-(L\bmod t)}$, and $t\lfloor L/t\rfloor\ge L/2$. For divisors as small as $q\ge2^{\delta L}$ with fixed $\delta>0$, suppose $J\log(1+4|c|^{u-1})=o(L)$. Then $E_L\ge (\delta\log2-o(1))L$, since $Q\le 2^{L+1}$. Consecutive blocks also give $E_t\ge E_L/\lceil L/t\rceil$, by bounding the largest atom of a shorter final block below by that of a full $t$-block. This gives a positive exponent at every $t\le L$ and $E_t/t\ge\delta\log2-o(1)$ for $t=o(L)$. Log support is at least $E_t$ throughout.

For a prime divisor $p=q$ and $x\ne1$, (3) also controls the near-maximal exponential sum at the short prefix. If $N_a$ counts the residues $h$ with $|\sum_{j<a}\exp(2\pi i h x^j/p)|\ge a-1$, then $N_a/p\le e^4\exp(-E_{a-1})$ for $2\le a\le L+1$. In fact for the counted phases $z_j$ the sum of squared distances to their mean direction is at most two. Also $|z_j+z_{j+1}|\ge1$, so $v_j=|z_j+z_{j+1}|^2/4\ge1/4$. The triangle inequality for squared distances gives $\sum(1-v_j)\le2$. Consequently $\prod v_j\ge e^{-4}$, using $\log v\ge-2(1-v)$ on $[1/4,1]$. The mean of this product over all $h$ is the fair collision probability at width $a-1$ by character orthogonality and the substitution $h\mapsto(x-1)h$. That probability is at most the largest atom. [The adjacent-phase estimate](../2026-12-14/when-binary-subset-sums-fill-a-cyclic-modulus-at-a-root-of-two.md#near-maximal-frequencies-at-the-original-prefix)

At every divisor $q$ above, the subgroup generated by $y$ contains the distinct positive integers $2^i|c|^{2j}<q$. For example take $0\le i\le\log q/(3\log2)$ and $0\le j\le\log q/(6\log|c|)$. Distinct valuations at two distinguish $i$, and then $|c|$ distinguishes $j$. Thus

~~~math
              \operatorname{ord}_q(x)\ge
              \frac{(\log q)^2}{18u\log2\log|c|}.
~~~

In particular if $\log q\asymp L$ and $u\log|c|=o(L)$, the ratio of the order to the binary width tends to infinity. Taking $q=Q$, fixed $c$, coprime $J,L$ and $Ju=o(L)$ with $\gcd(u,L)=1$ gives arbitrarily large explicit odd moduli satisfying (3). For $J=1$ the multipliers are powers of two. To require that one generate $\langle2\rangle$ at a given prime, the additional condition is $\gcd(u,\operatorname{ord}_p(2))=1$. The condition $\gcd(u,L)=1$ in (2) concerns the valuations of the lifts.

## A stride sharing a divisor with the width

For $d=\gcd(u,L)$, put $T=L/d$, $w=u/d$. The $T$ sites $i<T$ have distinct residues $r_i=ui\bmod L$, which run through the multiples of $d$ below $L$. The sites in each group $i+tT$ lift to $\theta^{r_i}c^{\lfloor ui/L\rfloor}c^{wt}$. For any nonempty mask, let $e_i$ be the min-entropy of $\sum_{i+tT\in I}\varepsilon_{i+tT}c^{wt}\bmod 2^d$. The bound (2) holds with $|I|\log2$ replaced by $\sum_{i<T}e_i$ and the numerator $2R|c|^h$ replaced by $3R|c|^h$.

Indeed $d$ is coprime to $J$. In each ordinary power-basis coordinate the bases of successive groups hence differ in two-adic valuation by $d$ or more. For a fixed coordinate endpoint, reveal the groups in order of increasing valuation. Modulo $2^d$ in its own digit position, each new group must take a value prescribed by the endpoint and the earlier groups. Its odd prefactor is invertible. The independent groups therefore hit any one lifted endpoint with probability at most $\exp(-\sum_i e_i)$. The coordinate span used in (2) now has repeated values $r_j$. For each fixed $r_i$, the absolute weights in its group form a geometric progression of ratio $|c|^w\ge3$. Their sum is at most $\tfrac32$ times their maximum, so use $3R|c|^h$ in place of $2R|c|^h$ in (2).

For the full word an explicit lower bound is $\sum_i e_i\ge Tk\log2$ where

~~~math
 k=\min\left\{d,\ 1+\left\lfloor
              \frac{(d-1)\log2}{w\log |c|}\right\rfloor\right\}.
~~~

The first $k$ letters of each group have distinct integer sums by the largest changed place in radix $c^w$. Their total span is less than $2^d$, since the sum of absolute powers is at most $\tfrac32|c|^{w(k-1)}\le\tfrac32 2^{d-1}$. Conditioning on the other letters proves the bound. This also yields a fixed positive exponent for bounded $w,|c|$ and $Ju=o(L)$ at the full modulus, allowing $d$ to grow.

The [generator reduction for the doubling orbit](../2026-12-14/the-worst-binary-growth-among-generators-of-the-doubling-orbit.md) permits arbitrary eligible generators. The congruence and stride estimates above cover a subset of that problem. Earlier [rational-multiplier estimates](../2026-12-09/uniform-mixing-for-rational-multipliers-of-growing-height.md) give near-full support for all slopes of subpower height on a density-one set of primes. The [moving-root estimate](balanced-signed-returns-when-a-power-is-three-halves.md#a-bound-for-words-at-a-rational-target) uses a fixed rational target or its height. Here $x^J=2^u$ can have growing height at growing $J$, and the bound applies at each specified divisor.
