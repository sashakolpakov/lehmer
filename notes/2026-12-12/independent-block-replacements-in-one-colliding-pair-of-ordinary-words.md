# Independent block replacements in one colliding pair of ordinary words

Fix an odd prime $p$, an invertible mark $x$, and $m$ sites with weights $1,x,\ldots,x^{m-1}$. Take independent fair binary words $U,V$ and put $E=-\log\Pr(U(x)=V(x))$. This is at most $\log |S_m(x)|$. An edit preserves the primary sum at $x$. Fix an integer $t\ge2$ and charge each edit changing more than $t$ sites its Hamming weight. Other edits have zero charge. Paths may use the whole original word.

Suppose $m=\lfloor\log_2 p\rfloor$, the order of $x$ is at least $2m$, and $E=o(m)$. Fix $0<\eta<1/2$. There are positive constants depending only on $t$ with the following consequence. Choose an integer block length
```math
                   C_t(E+\log(2m/\eta))\le L\le m .
```
Partition the word into $B=\lfloor m/L\rfloor$ prescribed consecutive blocks with lengths in $[L,2L]$. At least a fraction $1-\eta$ of the colliding ordered pairs have all of the following properties at once, for sufficiently large $m$.

- In each block there is a list of at least $e^{c_tL}$ binary settings, including its original setting from $U$. Every setting agrees with both words wherever $U$ and $V$ agree, and preserves the exact primary subtotal of that block.
- All choices from the $B$ lists can be made independently. The resulting words lie in pairwise distinct components under $t$-site edits, even when a path is allowed to change agreeing sites or leave the blocks that distinguish the choices. The lists give at least $e^{c'_t m}$ components at the *same* primary endpoint.
- Choices differing on $k$ blocks require total charge at least $c''_t kL/\log(em/(kL))$ on any connecting path. In particular a fixed positive fraction of different block choices costs a positive fraction of the word. There is always a path that uses one edit per differing block, each confined to that block.

These claims concern simultaneous choices inside the disagreement set of one ordinary collision. A count of components at an endpoint by itself gives no such product of lists. The statements below supply an individual-prime version with explicit constants for a given auxiliary additive reading.

## A finite certificate for the product of lists

Write $Y(w)=\sum_i w_i y_i$ in an abelian group. Assume that $Y$ is unchanged by $t$-site primary edits and that, for every set $I$ of sites and every target $z$,
```math
               \Pr\left(\sum_{i\in I} A_i y_i=z\right)\le e^{-a|I|}
               \qquad(0\lt a\le\log2)
               \tag{1}
```
for independent fair bits $A_i$. For geometric high-order marks with $E/m$ sufficiently small in terms of $t$, the short-multiple gcd construction gives a reading of this kind with $a=a_t>0$ uniform in $p$. It uses polynomial remainder modulo a common divisor of the short edits having uniformly positive logarithmic Mahler measure. If there are no nonzero short edits one can take $Y(w)=w$. The cited result uses a ceiling for logarithmic width. One may pass to that ceiling and then restrict its reading to the original sites since appending a fair bit increases the collision entropy by at most $\log 2$. [Bounded-move invariant and its arbitrary-mask estimate (3)](../../solved-conjectures/research/lehmer-mahler-measure/how-small-the-components-of-a-binary-fiber-remain-under-bounded-moves.md)

Let $D$ be the disagreement set of $U,V$ and put $J_i=D\cap I_i$ in block $I_i$. Given $D$, the bits of $U$ on $D$ are independent fair bits before conditioning on collision. Define $p_i$ as the fraction of settings on $J_i$ having the same primary subtotal as $U$ there. For $h=E+\log(4m/\eta)$, except on conditional probability at most $\eta$, we have simultaneously
```math
                       |J_i|\ge L/3,\qquad p_i\ge e^{-h}
                       \quad(1\le i\le B)
                       \tag{2}
```
whenever $L\ge 128h/a$. Indeed $|J_i|$ has a fair binomial law before conditioning, and the probability that it is below $L/3$ is at most $e^{-L/18}$. For the second assertion expose $D$ and all bits of $U$ outside $J_i$. A global collision prescribes one value, if any, of the primary subtotal on $J_i$ because two is invertible. The event of collision and $p_i<e^{-h}$ therefore has unconditional probability at most $e^{-h}$. A union bound followed by division by $e^{-E}$ proves (2).

Fix a pair satisfying (2). In each block keep the setting from $U$ and sample $N-1$ additional settings independently and uniformly in its local primary fiber, for $N=\lfloor e^{aL/32}\rfloor$. Samples in different blocks are independent. For each pair of label choices differing on a set of $k$ blocks, cancel the common labels. In each remaining block at least one of the two labels was randomly sampled. Fix the other label there. The $k$ unfixed settings have joint density at most $e^{kh}$ relative to fair bits on the union of the corresponding $J_i$. Subtracting rather than adding the bits of a whole block translates the law of its unconditioned fair subtotal, so (1) bounds the probability of any prescribed auxiliary difference by
```math
                          e^{kh-akL/3}.
                          \tag{3}
```
This use of (1) on the union of the active sites controls sums of *all* the independent block changes.

Let $V_m(r)=2^r\binom{m+r}{r}$ for integral $r\ge0$. At most this many auxiliary values are representable by signed integer coefficient vectors of one-norm at most $r$, by first distributing the absolute values and then choosing signs. Let $r_k$ be the largest $r$ satisfying $\log V_m(r)\le akL/16$. The probability that some pair with $k$ changed labels has auxiliary difference representable at cost at most $r_k$ is bounded by
```math
                   {B\choose k}N^{2k} e^{kh-akL/3}V_m(r_k).
```
There are no choices to count on the other blocks since their terms cancel. With $L\ge128h/a$, summing this over $k\ge1$ costs at most $\sum_{k\ge1}e^{-akL/8}<1$. Choose a table with none of these coincidences. On a primary path the uncharged moves preserve $Y$, and the charged moves give a signed integer vector with one-norm at most their total charge. Thus any connecting path costs more than $r_k$, proving the separation including distinctness of every product setting. For an explicit scale choose $\delta>0$ small enough in terms of $a$. The estimate $\binom{m+r}{r}\le(e(m+r)/r)^r$ gives
```math
                 r_k\ge\left\lfloor
                   \frac{\delta kL}{\log(em/(kL))}
                         \right\rfloor .
```
Indeed, writing $v=\log(em/(kL))\ge1$, the exponent divided by $kL$ is at most $\delta[1+\log(4v/\delta)/v]$ at this scale. Taking it at most $a/16$ suffices. Finally $BL\ge m/2$ and $\log N\ge aL/64$ in the stated range. This gives the exponential product size.

## A test in the original finite group

At a fixed mark and block layout, one can disprove the displayed product property just by showing that the graph of $t$-site primary edits admits no such product of locally constant-subtotal lists in any fiber. In the range where (1) holds, absence of the product gives the explicit bound
```math
                \log |S_m(x)|\ge E>
                        aL/128-\log(4m/\eta)
```
whenever absence holds for a fraction greater than $\eta$ of colliding pairs. For fixed $t$ the complementary regime, where $E/m$ exceeds the threshold of the bounded-move theorem, already has exponential support. The potential gain is that a macroscopic lower bound on the block length needed to realize these products would suffice. Establishing such a restriction uniformly at the high-order marks in the finite-field formulation remains open.
