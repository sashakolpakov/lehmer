# Ordinary binary radix collisions at arbitrarily slowly growing widths

Let $p$ be prime, $Q=\ln p$, $n=\lceil\log_2p\rceil$, and $S_w(x)$ the ordinary binary subset sums of the first $w$ powers of $x\in\mathbb F_p^\times$. Fix any function $s=s(p)\to\infty$ with $s\le Q^{1/3}$. Define
~~~math
 k=\lfloor Q/s\rfloor,\qquad B=Q/k,\qquad q_j=\max(2,\lfloor e^{B/j}\rfloor)
                  \quad(j\ge1).
~~~
For a radix $q$, test the map
~~~math
   S_w(x)^k\longrightarrow\mathbb F_p,\qquad
   (y_0,\ldots,y_{k-1})\longmapsto\sum_{i=0}^{k-1}q^iy_i.             \tag{1}
~~~
A collision means two *distinct tuples of residues* have the same image. Two words representing the same digit count as just one digit.

Use one prescribed radix per prime if desired. Write $X=2^{\lfloor\log_2p\rfloor}$, and let $j(p)$ be the unique positive integer with
~~~math
         2-2^{1-j(p)}\le p/X < 2-2^{-j(p)} .
~~~
Each fixed $j$ receives a fixed positive fraction of every dyadic interval. The radix $q_{j(p)}$ depends only on $p$.

**A positive uniform Mahler gap is equivalent to the existence of a constant $C\ge10$ such that (1) has a collision at $w=\lceil CB\rceil$ and $q=q_{j(p)}$ for every $x$ of order at least $n$ at all sufficiently large primes.** Requiring this on a density-one set of primes gives the same equivalence. Thus one may use $s=\ln\ln\ln p$, or any more slowly growing divergent scale. One may use only powers of the single integer two, replacing every $q_j$ throughout by $2^{\max(1,\lfloor B/(j\ln2)\rfloor)}$. In that formulation the array of available weights is $2^{ri}x^l$, $0\le i<k$, $0\le l<w$, with prescribed spacing $r=\max(1,\lfloor B/(j(p)\ln2)\rfloor)$. The growing number $k$ of radix positions retains the comparison with $p$. The sought uniform $C$ remains open.

## Where a collision is already forced

For any radix at all, $|S_w(x)|>e^B$ forces a collision by pigeonhole. In particular it suffices that the first $\lfloor B/\ln2\rfloor+1$ binary positions have distinct subset sums. When (1) is injective at $w=\lceil CB\rceil$, $C\ge10$, those earlier positions contain a collision. Trim the zero ends from its nonzero signed difference and factor it. Some monic irreducible factor $P$ of degree $d\le B/\ln2$ vanishes at $x$ modulo $p$, has constant coefficient of modulus one, and has logarithmic Mahler measure $H\le\tfrac12\ln w$ by Jensen and Parseval. A cyclotomic factor of degree $d$ would have conductor at most $2d^2<n$ and could not have this root of order at least $n$.

Every binary equality of width $w$ lifts to a root $\alpha$ of this $P$. Indeed a nonzero native signed difference has absolute norm at most $w^d e^{(w-1)H}<p$ for large $p$ because $w\ln w=o(Q)$. Its norm cannot vanish modulo $p$. Conversely native equalities reduce automatically. Write $Y_w(\alpha)=|S_w(\alpha)|$.

The reflected Gaussian inequality for native binary collisions gives $w^{-1}\ln Y_w(\alpha)\ge A_t(H)$ for every integer $t\ge1$, where with $\vartheta(z)=\sum_{j\in\mathbb Z}e^{-zj^2}$ one has
~~~math
 A_t(H)=H+\frac{\ln\vartheta(\pi^2t)-\ln\vartheta(\pi^2t e^{-2tH})}{t}.
~~~
The function is increasing in $H$ by its original theta quotient. For $t=\lfloor C/2\rfloor$ and $H_0=(1+e^{-C})/C$ the second theta argument exceeds $1.4C$, since $t\ge0.4C$ and $2tH_0\le1+e^{-C}$. The inequality $\ln\vartheta(z)\le2e^{-z}/(1-e^{-3z})<3e^{-z}$ for $z\ge1$ gives $A_t(H_0)>1/C$ for $C\ge10$. Consequently injectivity at this scale forces
~~~math
                              H<(1+e^{-C})/C.                           \tag{2}
~~~
This applies to every marked irreducible factor of the short collision. For fixed $C$ all exceptions to a radix collision at a given prime together account for at most $\exp(O_C(B/\ln B))$ multipliers, by the bounded-measure polynomial count through degree $\lfloor B/\ln2\rfloor$. If all nontorsion units have $H\ge h>0$, choose $C$ with $(1+e^{-C})/C<h$. This forces a collision at *every* radix, every sufficiently large prime, and every indicated multiplier. [Native collision inequality](../../research/lehmer-mahler-measure/how-many-multipliers-can-have-binary-support-below-the-lehmer-number-threshold.md#finding-one-label-before-preserving-every-endpoint) · [Bounded-measure polynomial count](../2026-12-11/bounded-mahler-polynomial-count-for-the-prime-stride-proof.md)

## Why the balanced radix stays injective at a smaller source

Fix a nontorsion unit $\alpha$ of degree $d$ with $H<1/C$. At any scalar reduction $x$ take $q=q_d$. For each conjugate $z$ put $G_z=\sum_{j=0}^{w-1}|z|^j$ and $G=\prod_zG_z$. For any difference of two digit words $F$, $|F(z)|\le G_z$. Thus $|N(F(\alpha))|\le G\le w^d e^{(w-1)H}$. At $w=\lceil CB\rceil$, for some fixed $\delta>0$ one has $G\le e^{(1-\delta)B}$ for large $p$. Also $d\ln q=B+o(1)$ and $(k-1)d\ln q\le Q-B$ exactly. Rounding the radix down ensures the latter inequality even for very large $k$.

Suppose two distinct tuples gave a collision. Choose polynomial representatives for all their digit differences $F_i$, using zero whenever the two digit residues agree. Their total $D=\sum_{i<k}q^iF_i(\alpha)$ has norm divisible by $p$, and
~~~math
                   |N(D)|\le(2q^{k-1})^d G<p .
~~~
Therefore $D=0$. At the first differing digit $i$ this implies $F_i(\alpha)\in q\mathbb Z[\alpha]$, by dividing the exact equality by $q^i$. That element is nonzero because its reduction at $x$ is nonzero. Its norm has modulus at least $q^d$, contrary to $G<q^d$. This proves injectivity. For the power-of-two choice, $B-d\ln2<d\ln q\le B$, which gives the same strict inequalities. The argument uses no restriction on the multiplicative order of a reducing root.

More generally it proves injectivity for every integer $q\ge2$ simultaneously whenever $q^d>G$ and $(2q^{k-1})^dG<p$. In particular, at a fixed source with $H<1/C$, every integer $q$ between $1+\lfloor e^{(1-\delta)B/d}\rfloor$ and $\lfloor e^{B/d}\rfloor$ works for all sufficiently large $p$, with $\delta>0$ as above. This is a fraction tending to one of the integer radices up to $e^{B/d}$.

If the gap is zero, for any proposed $C$ fix such an $\alpha$. In the fixed positive-length subinterval for $j(p)=d$ in each sufficiently large dyadic interval, a fixed positive fraction of primes split completely in its splitting field by Chebotarev. Removing divisors of the nonzero norms $N(\alpha^i-1)$ through $i\le\lceil\log_2(2X)\rceil$ costs $O_\alpha((\ln X)^2)$ primes in $(X,2X]$. The remaining reductions have order at least $n$. Thus the one prescribed radix fails to give a collision on a positive proportion of primes in each sufficiently large dyadic interval, proving the converse. [Split-prime order argument](the-first-fourier-index-of-a-target-theta-series-at-the-benchmark-width.md#the-first-fourier-index-at-an-individual-multiplier)

## The full binary count from two tests on short words

There is an all-prime implication for the original width $n$, using purely finite-group hypotheses. Fix $C>10$, let $b=\lfloor\sqrt B\rfloor$, and suppose the first $b$ sites contain an ordinary collision. Suppose also that some radix gives an injective map (1) at width $\lceil10B\rceil$, whereas at width $\lceil CB\rceil$ this map has a collision for each of $q_1,\ldots,q_b$. Then along any such sequence of inputs of order at least $n$,
~~~math
             \liminf\frac{\ln|S_n(x)|}{\ln p}
                   \ge \frac{A_{\lfloor C/2\rfloor}(1/C)}{\ln2}>0 .     \tag{3}
~~~
Indeed use a marked irreducible factor of the $b$-site collision. Its degree satisfies $d<b$. The proof of (2) transfers every width-$\lceil10B\rceil$ binary equality at this factor and gives $H<(1+e^{-10})/10$. The balanced-radix argument now works uniformly whenever $H\le1/C-\eta$, for any fixed $\eta>0$. Here $d\ln w=o(B)$, $d\ln q_d=B-o(B)$ and $2^d=e^{o(B)}$, for either choice of radix. Since there was a collision also at $q_d$, one must have $H\ge1/C-o(1)$. Finally $d\ln n+(n-1)H<Q$ for large $p$, so every width-$n$ binary equality lifts as well. Apply the native bound at width $n$. This proves (3). Injectivity need only hold at one short width and the longer test uses ordinary digits throughout.

## The first collision at a small Salem unit

For any fixed Salem number $\beta\le6/5$ of degree $d$, put $H=\ln\beta$ and $u=d-2$. At **every** scalar reduction at an odd prime, the first width giving a collision at the balanced radix $q_d$ satisfies
~~~math
           w_{\rm first}=\frac{B-u\ln B}{H}+O_\beta(1).                \tag{4}
~~~
Indeed exactly one conjugate expands, one contracts and $u$ have modulus one. Thus $G\le c_\beta e^{wH}w^u$. At a sufficiently large fixed number of sites below the displayed center this gives $2^dG<e^B$ and $G<q_d^d$ for either choice of radix. The norm and divisibility argument gives injectivity. At a sufficiently large fixed number of sites above the center the all-prime Salem support bound $|S_w(x)|\gg_\beta\min(p,e^{wH}w^u)$ gives more than $e^B$ distinct digits. Pigeonhole gives a collision for every radix, including $q_d$. The digit sets increase with the width, proving (4). [Ordinary Salem support and its neutral-root factor](a-degree-uniform-neutral-root-factor-in-ordinary-salem-subset-sums.md)

For the degree-ten benchmark $\tau$, the logarithmic correction in (4) is eight. It counts the eight neutral conjugates, since ordinary digits bound the expanding and contracting geometric series separately. At every degree the remaining task in the positive-gap criterion is to force a collision at one fixed multiple of $B$ uniformly in $p$ and $x$.
