# A Gram bound for the Abel derivative ratio without an additive error

For an integer $n\ge2$ and $2^{n-1}<p\le2^n$ prime, let $a_h(p)$ be the smaller of $2^h$ and the least squared covolume of a rank-$`h`$ lattice of integer relations on
~~~math
                 1,x,\ldots,x^{n-1}\pmod p
~~~
at any $x\in\mathbb F_p^\times$ with $`\varphi(\mathop{\mathrm{ord}}_p x)\ge n`$. Use the fallback $2^h$ if needed. Write $c_h$ for the prime mean of $1/a_h(p)$ in this interval, with $c_0=1$. Set $n=4k$ and form the [finite polynomial and normalized derivatives](abel-derivative-ratios-of-the-prime-average-by-rank.md)
~~~math
     F_n(z)=\sum_{h=1}^{2k} c_h z^h,\qquad
     U_j=\frac{F_n^{(j)}(1/2)}{j!},\qquad
     D_k=2-\frac{U_{k+1}}{U_k}.
~~~

For a monic integer polynomial $P$ let $\Delta_l(P)$ be the Gram determinant of the coefficient vectors of $P,TP,\ldots,T^{l-1}P$, with $\Delta_0=1$. Define
~~~math
     Q_n=\min\left(\{2\}\cup
           \left\{\frac{\Delta_{n-d}(P)}{\Delta_{n-d-1}(P)}
              :d=\deg P\lt n\right\}\right),                              \tag{1}
~~~
where $P$ ranges over minimal polynomials of nontorsion algebraic units. This is a finite rational calculation. Each quotient exceeds $M(P)^2$ by the monic extremal problem and strict Jensen–Parseval inequality as in [the shift calculation (7)](one-integer-ratio-at-the-full-width-of-a-prime-cycle.md#one-later-increment-comes-from-a-polynomial). Thus only $M(P)<\sqrt2$ matters, and the coefficient of $T^i$ has magnitude at most $\sqrt2\binom di$ by taking elementary symmetric functions. One can simply use the integer boxes $2\binom di$.

**Theorem.** For all sufficiently large $k$,
~~~math
        \boxed{\displaystyle
          D_k\ge 2-\frac1{Q_{4k}-1/2}
               =\frac{4(Q_{4k}-1)}{2Q_{4k}-1}.}                       \tag{2}
~~~
Consequently,
~~~math
                 D_k\ge (18-o(1))
                           \left(\frac{\ln\ln k}{\ln k}\right)^3 .      \tag{3}
~~~
The factor $18$ uses [Louboutin's $9/4$ in the account by Voutier](https://arxiv.org/pdf/1211.3110#page=2). Indeed the log measure of every candidate of degree below $4k$ is at least $(9/4-o(1))(\ln\ln k/\ln k)^3$ by eventual monotonicity and finiteness at bounded degree and bounded measure. Apply this to (1) and use the increasing function on the right in (2).

Both sides of (2) have the same limit by the [Abel ratio theorem](abel-derivative-ratios-of-the-prime-average-by-rank.md) and the fixed-polynomial shift estimate below. Inequality (2) controls the direction of the comparison even when this limit is zero. It strengthens the bound of order $k^{-1/2}$ obtained from coefficient monotonicity. A fixed positive saving along any unbounded sequence would give the uniform exponential growth of ordinary binary sums. This remains open.

## Removing rows

Put $q=1/Q_n$ and $u=\ln\sqrt2$. Fix $p,x$ as above, and let $N_x$ be a greatest-rank minimizing lattice in the modular kernel for the objective
~~~math
                   (n-\mathop{\mathrm{rank}}N)u+\ln\det N .
~~~
As throughout, $\det N$ means covolume in its span. If $N_x\ne0$, all its rows have a common irreducible noncyclotomic factor over $\mathbb Q$. Indeed apply [the two paddings and the later equal codimensions](one-integer-ratio-at-the-full-width-of-a-prime-cycle.md#one-later-increment-comes-from-a-polynomial) at width $n$. The two paddings carry $N_x$ into a lattice of multiples of a primitive polynomial with nonzero constant term. Its degree is below $n$, and a factor vanishing at $x$ cannot be cyclotomic by the totient condition. That factor has measure below $\sqrt2$ by (7) there and the increment bound $B_n-B_{n-1}\le u$ from concavity. Hence it is the minimal polynomial of a unit up to sign.

Every nonzero sublattice of $N_x$ admits a rank-one deletion decreasing its **squared** covolume by a factor at least $Q_n$. Require vanishing of its highest used coordinate. Take a generator of the rank-one quotient and project it orthogonally off the kernel of this coordinate. The resulting polynomial still has the common factor $P$ over the reals and its top coefficient is a nonzero integer. At top degree $j$ its squared norm is at least
~~~math
             \frac{\Delta_{j-d+1}(P)}{\Delta_{j-d}(P)}\ge Q_n.
~~~
Here the first bound minimizes the norm of $P$ times a monic real polynomial. These minima decrease weakly with the allowed degree, by multiplying a competitor by $T$, and $j<n$.

Let $b_h(p)$ be the largest reciprocal squared covolume from rank-$`h`$ lattices inside any $N_x$ at this prime, with zero if none exists and $b_0(p)=1$. Write $b_h$ for its prime mean. We have
~~~math
               b_h(p)\le q b_{h-1}(p),\qquad b_h(p)\le 1/a_h(p).
                                                                         \tag{4}
~~~
Now take an arbitrary rank-$`h`$ lattice $M$ in the modular kernel. Its intersection with the span of $N_x$ lies in $N_x$ by primitivity in the kernel. If this intersection has rank $j$, orthogonal projection off the span of $N_x$ gives a lattice of determinant at least $e^{(h-j)u}$. Otherwise adjoining $M$ to $N_x$ improves the objective, since the intersection with the span adds no index. Factoring $\det M$ across this projection gives
~~~math
                  1/a_h(p)\le\max_{0\le j\le h}2^{j-h}b_j(p).           \tag{5}
~~~
The fallback is included by $j=0$. This step is useful because a rank minimizer need not itself have been selected by the penalized objective.

## How to pay for the ranks outside the minimizing lattice

We need the range of $q$. Write $R=\inf_\alpha M(\alpha)^2$ over nontorsion units. Then $Q_n\to R$, since each quotient exceeds $M(P)^2$ and for each fixed $P$ it tends to $M(P)^2$ by the [Gram increment estimate (2)](../2026-12-16/a-uniform-mahler-estimate-for-the-gram-determinants-of-sparse-relations.md). The [degree-ten example](../2026-12-15/a-logarithm-free-dyadic-degree-test-from-graeffe-coefficients.md#a-coefficient-below-the-lehmer-branch-certifies-a-smaller-measure) has measure below $1.1763$. Thus for large $k$ we have $18/25\le q\le1$. Also by the [uniform coefficient rate (3)](abel-derivative-ratios-of-the-prime-average-by-rank.md#the-uniform-exponential-rate-of-the-coefficients),
~~~math
                        c_{2k}=q^{2k}\exp(o(k)).                      \tag{6}
~~~

Put $b_{2k+1}(p)=0$ and set
~~~math
      \delta_i(p)=q b_{i-1}(p)-b_i(p)\ge0
          \quad(1\le i\le 2k+1),\qquad
      \delta_i=\mathop{\rm mean}_p\delta_i(p).
~~~
For $j<h$ we have
~~~math
    2^{j-h}b_j(p)
      =(2q)^{j-h} b_h(p)
        +\sum_{i=j+1}^{h} 2^{i-h}(2q)^{j-i}\delta_i(p).
~~~
In the sum $(2q)^{j-i}\le1/(2q)$. Consequently (4)–(5) imply
~~~math
       0\le c_h-b_h\le\frac1{2q}\sum_{i=1}^h 2^{i-h}\delta_i
                           \qquad(1\le h\le 2k).                     \tag{7}
~~~
This estimate follows by taking the maximum **before** averaging.

Use the weights
~~~math
     W_h=\binom h{k+1}2^{k+1-h},\qquad L_h=W_h-qW_{h+1},
~~~
with $W_h=0$ for $h\le k$. The binomial identity gives
~~~math
 \begin{aligned}
     (1-q/2)U_{k+1}-q U_k
       &=\sum_{h=k}^{2k} L_h c_h
       \\ &=-\sum_{i=1}^{2k+1} W_i\delta_i
                         +\sum_{h=k}^{2k} L_h(c_h-b_h).
 \end{aligned} \tag{8}
~~~
Let $S$ be the first $h\ge k+1$ at which $L_h\ge0$, allowing $S>2k$. The ratio $W_{h+1}/W_h=(h+1)/(2(h-k))$ decreases, and
~~~math
                S=sk+O(1),\qquad s=1/(1-q/2)\ge25/16 .
~~~
For $m\ge S$, telescoping gives
~~~math
            \sum_{h=m}^{2k}2^{m-h}L_h\le W_m.
~~~
Indeed the later coefficients are nonpositive after collection because $2q\ge1$. Empty sums are zero. Keeping only the nonnegative terms in the last sum in (8) and using (7) therefore bounds it above by
~~~math
          \frac1{2q}\sum_{i=1}^{2k+1}
                     2^{i-\max(i,S)} W_{\max(i,S)}\delta_i .           \tag{9}
~~~

Put $J=\lceil4k/3\rceil+2$. For $h\ge J$ the sequence $2^{-h}W_h$ is decreasing by the displayed ratio. For large $k$ we have $J<S$. Thus (8)–(9) give the upper bound
~~~math
            -\left(1-\frac1{2q}\right)
                 \sum_{i\ge J}^{2k+1}W_i\delta_i
                +O\left(W_S 2^{-S}(2q)^J\right),                      \tag{10}
~~~
using $\delta_i\le q^i$ for the earlier terms.

## The endpoint absorbs the earlier terms

For each $J\le j\le2k$,
~~~math
           b_j(p)=\sum_{i=j+1}^{2k+1} q^{j-i}\delta_i(p).
~~~
By monotonicity of $2^{-i}W_i$ on this range,
~~~math
       W_i\ge W_{2k+1} 2^{i-(2k+1)}
           \ge \tfrac12 W_{2k+1} 2^{j-2k}q^{j-i}\qquad(i>j).
~~~
Hence the sum of $W_i\delta_i(p)$ over $i\ge J$ dominates $\tfrac12 W_{2k+1}$ times the maximum of $2^{j-2k} b_j(p)$ over $J\le j\le 2k$. Terms with $j<J$ in (5) at $h=2k$ are at most $2^{-2k}(2q)^J$. Averaging gives
~~~math
      \sum_{i=J}^{2k+1}W_i\delta_i
           \ge \tfrac12 W_{2k+1}\left(c_{2k}-2^{-2k}(2q)^J\right)
           \ge \tfrac13 W_{2k+1}c_{2k}                                \tag{11}
~~~
eventually, by (6) and $2q\ge36/25$.

To compare with the positive term of (10), Stirling's formula at $S=sk+O(1)$ gives
~~~math
   \ln(W_S q^S)=k\ln\frac{q}{1-q/2}+O(\ln k),\qquad
   \ln(W_{2k+1}c_{2k})=k\ln(2q^2)+o(k).
~~~
For the first equality use $s-1=qs/2$. The log ratio of the error scale in (10) to $W_{2k+1}c_{2k}$, divided by $k$, is consequently
~~~math
           -\ln(2q-q^2)-(s-4/3)\ln(2q)+o(1).
~~~
The main term decreases on $[18/25,1]$. At $18/25$ it is negative since
~~~math
          (625/576)^{48}<(36/25)^{11},
                 \qquad 25/16-4/3=11/48 .
~~~
Thus the positive term is exponentially smaller than (11). Equations (8) and (10) show $(1-q/2)U_{k+1}-q U_k<0$. This proves (2).

The comparison makes no assumption that the one-step ratio $a_{h+1}(p)/a_h(p)$ itself dominates $Q_n$. The projection in (5) can remove several ranks at once, which is why the two ends of the weighted sum have to be compared.
