# A bounded ratio of three counts of ordered dilates

There is a Tauberian test in the prime cycles in which **any finite upper bound** on a ratio suffices. If uniform growth fails, the ratio tends to one outside a sparse set but has unbounded peaks. The [strongest test](#a-single-ratio-with-step-two) uses a single ratio at the last change of a maximizing size for each cutoff. The proof gives a finite implication with explicit constants. The upper bound at the exceptional indices is open.

## Three integer counts

Let $p$ be an odd prime, $n=\lceil\log_2 p\rceil$, and $x$ a nonzero residue with multiplicative order at least $n$. Put

~~~math
   S=S(p,x)=\left\{\sum_{i=0}^{n-1}\epsilon_i x^i:
                                  \epsilon_i\in\{0,1\}\right\}.
~~~

Count a quadruple $(p,x,y,t)$ if $y\in\mathbb F_p$, $1\le t\le n$, and the following map is injective:

~~~math
          S^t\longrightarrow\mathbb F_p,\qquad
            (s_0,\ldots,s_{t-1})\longmapsto
                      s_0+y s_1+\cdots+y^{t-1}s_{t-1}.
~~~

Equivalently $S+yS+\cdots+y^{t-1}S$ has exactly $|S|^t$ elements. We can distinguish the $t$ labelled slots by ordering them. For integers $k\ge4$ and $j=k,k+1,k+2$ let

~~~math
  \begin{aligned}
     N_k(j)&=\sum_{\substack{\text{counted quadruples}\\n\le k}}
                        2^{4(k^2-n^2)}(t!)^j,
     \\ R_k&=\frac{N_k(k)N_k(k+2)}{N_k(k+1)^2}.
  \end{aligned}                                                       \tag{1}
~~~

Each term counts $j$ independent orderings and $4(k^2-n^2)$ free bits. The free bits implement one fixed weight $2^{-4n^2}$ after a common rescaling, making the tail estimates elementary. The orderings give the increasing spacing between consecutive factorials used below. The same quadruples occur in all three counts. In particular $R_k\ge1$ by Cauchy–Schwarz.

**Theorem.** Exactly one of the following holds.

1. There is a $c>0$ such that $|S(p,x)|\ge p^c$ for all eligible pairs. Then $R_k=1+O(e^{-c'k})$ for some $c'>0$.
2. There is no such $c$. Then $\limsup_{k\to\infty} R_k=\infty$.

Thus $R_k=O(1)$ suffices for [uniform exponential growth](one-coefficient-of-the-cayley-distance-polynomial-at-linear-radius.md#the-exact-limiting-exponent). There is also a quantitative finite statement. Suppose

~~~math
      R_k\le C\quad(k_0\le k\le K),\qquad
      4\le k_0\le K,\qquad C\ge1 .
~~~

For any integer $t\ge k_0$ with $t+1>(2C+1)^2$ we then have

~~~math
   \boxed{\displaystyle
     |S(p,x)|\ge p^{1/(2t+3)}
     \quad\text{whenever}\quad
     8n^2\le(K+1)\log_2(t+1).}                                         \tag{2}
~~~

In particular a bound with any fixed onset and constant gives an explicit exponent independent of $p$.

## From a small sumset to many independent dilates

Write $s=|S|$. A counted quadruple satisfies $s^t\le p$. Conversely if $s<p^{1/(2t+3)}$, then a quadruple at this same pair with $t+1$ slots exists. Indeed $s\ge n+1$ by zero and the distinct powers, so $t+1\le n$ under this strict inequality since $p<2^n$. A collision in the map with $t+1$ slots gives a nonzero polynomial of degree at most $t$ in $y$, with all coefficients in $S-S$. There are at most $s^{2(t+1)}$ choices and each excludes at most $t$ residues. Since $t\le s$ their union misses at least one $y$.

This proves the equivalence between uniform growth and boundedness of the slot count, including at small primes. Also $t!\le n^t\le s^t\le p$ for every counted quadruple.

## One generating function and its moments

Define for $u\le0$

~~~math
  \begin{aligned}
       F(u)&=\sum_{p,x,y,t}\frac{2^{-4n^2}}{1-u\,t!},
    \\ M_j&=\frac{F^{(j)}(0^-)}{j!}=\sum_{p,x,y,t}2^{-4n^2}(t!)^j,
     \qquad r_j=\frac{M_{j+1}}{M_j}.
  \end{aligned}                                                       \tag{3}
~~~

All sums run over the counted quadruples. At width $n$ there are fewer than $2^{4n}$ of them and $t!<2^n$. These bounds justify every differentiation up to the endpoint by uniform convergence. In particular $M_0<1$. Each $M_j$ is at least $2^{-16}$ from $p=3,x=2,y=1,t=1$.

For $k\ge4$ and $k\le j\le k+2$ the part of $M_j$ with $n>k$ is bounded by

~~~math
     \sum_{n>k} 2^{-4n^2+4n+n(k+2)}
       \le\sum_{n>k}2^{-2n^2}\le2^{1-2(k+1)^2}.
~~~

The retained sum is at least $2^{-16}$. Put $\delta_k=2^{17-2(k+1)^2}$. With $Q_k=r_{k+1}/r_k$ it follows that

~~~math
     (1+\delta_k)^{-2}\le\frac{R_k}{Q_k}\le(1+\delta_k)^2,\qquad
        r_k\le(1+\delta_k)k! .                                        \tag{4}
~~~

Cauchy–Schwarz gives $Q_k\ge1$. Hence $r_j$ increases weakly and tends to the supremum of the factorials present, possibly infinity. Indeed $r_j\ge(M_j/M_0)^{1/j}$ for $j\ge1$, and any particular quadruple gives a lower bound on the latter tending to its factorial. If the slot counts are bounded with maximum $T$, the term $(T!)^j$ has a positive fixed coefficient in (3) and all smaller bases are at most $T!/T$ for $T>1$. This proves the exponential assertion by (4), with $R_k=1$ identically for $T=1$.

## A forced increase between consecutive derivatives

Let $a=t!$, $b=(t+1)!$ and $q=\sqrt{b/a}$. The open interval $(a,b)$ contains none of the bases of (3). Thus $(t'!-a)(t'!-b)\ge0$ at every slot count $t'$. Average this inequality with weights proportional to $2^{-4n^2}(t'!)^i$ to obtain

~~~math
                  r_i r_{i+1}\ge (a+b)r_i-ab.                         \tag{5}
~~~

Whenever $r_i<\sqrt{ab}\le r_{i+1}$, this forces

~~~math
                \boxed{Q_i\ge q-1+q^{-1}.}                            \tag{6}
~~~

Indeed if $r_{i+1}\ge a+b-\sqrt{ab}$ this follows immediately by division. Otherwise (5) gives

~~~math
       Q_i\ge\frac{r_{i+1}(a+b-r_{i+1})}{ab}.
~~~

The concave quadratic on the right has value $q-1+q^{-1}$ at both endpoints of $[\sqrt{ab},a+b-\sqrt{ab}]$. This proves (6). In particular if the slot counts are unbounded the increasing sequence $r_i$ crosses every sufficiently large threshold $\sqrt{ab}$. The crossing indices go to infinity, so (4) and (6) give the second alternative of the theorem.

For (2), a violation supplies a quadruple with $t+1$ slots at the offending width $n$. The comparison with its one term gives

~~~math
       r_{K+1}\ge (M_{K+1}/M_0)^{1/(K+1)}
                  \ge b\,2^{-4n^2/(K+1)}\ge\sqrt{ab}.
~~~

By (4), $r_{k_0}<\sqrt{ab}$ since $t\ge k_0$. Thus there is a crossing at some $k_0\le i\le K$. But $Q_i\le(1+\delta_i)^2 C\le2C$, contradicting (6) and $q>2C+1$. This proves the finite implication.

## How much can be proved without assuming growth?

There is a bound on the whole sequence away from a sparse set. For all large $K$,

~~~math
   \boxed{\displaystyle
     \sum_{k=4}^K \sqrt{1-R_k^{-1/2}}
                       \ll \left(\frac{\ln K}{\ln\ln K}\right)^3.}    \tag{7}
~~~

In particular $R_k\to1$ off a set of natural density zero in **both** alternatives. For each fixed $\epsilon>0$ the number of indices through $K$ with $R_k>1+\epsilon$ is $O_\epsilon((\ln K/\ln\ln K)^3)$. What is missing is an upper bound on the heights at these indices.

To prove (7), use the same cutoff $n\le K$ temporarily at all orders. Let $w_t$ be the sum of $2^{-4n^2}$ over the retained quadruples of size $t$. Write $T_K$ for the largest size present. The [ordinary binary estimate (4)](../2026-12-18/the-exact-lattice-cost-of-a-cycle-and-strict-increases-at-every-order.md#an-ordinary-prime-field-estimate-with-no-totient-condition) and the [degree bound](the-optimal-rate-from-one-new-power-on-an-arbitrarily-short-prefix.md#keeping-the-weight-fixed) give

~~~math
              \ln s\gg n(\ln\ln n/\ln n)^3
~~~

for all sufficiently large $n$. Since $s^t\le p$, it follows that $T_K\ll(\ln K/\ln\ln K)^3$, absorbing the finitely many small widths. This is the only part of the proof using a lower bound beyond the distinctness of the powers.

Define a real unit vector with nonnegative entries by

~~~math
       u_j(t)=\left(\frac{w_t(t!)^j}{\sum_l w_l(l!)^j}\right)^{1/2}
                        \qquad(1\le t\le T_K).
~~~

If $\widetilde R_k$ denotes (1) at the common cutoff, then

~~~math
    \widetilde R_k^{-1/2}=\langle u_k,u_{k+2}\rangle,\qquad
     \sqrt{1-\widetilde R_k^{-1/2}}
                   =\frac{\|u_k-u_{k+2}\|_2}{\sqrt2}.
~~~

For each fixed $t$ with positive weight the ratio $u_{j+1}(t)/u_j(t)$ decreases weakly with $j$ by log convexity of the denominator. Thus the coordinate increases and then decreases, allowing either part to be empty. On each parity of $j$ its total variation is at most two. Bounding the Euclidean distance by the sum of the coordinate changes and summing over both parities gives a bound $`2\sqrt2\, T_K`$ for the sum with the common cutoff.

For $4\le k\le K$ the same tail estimate as in (4) gives $(1+\delta_k)^{-1}\le R_k^{-1/2}/\widetilde R_k^{-1/2}\le 1+\delta_k$. Both inverse square roots belong to $[0,1]$. Returning to the original cutoffs therefore costs at most $\sum_{k\ge4}\sqrt{\delta_k}<1$ in (7). This proves (7). For the density assertion one may discard the indices with $1-R_k^{-1/2}>1/k$. Their number through $K$ is $`O(\sqrt K\,T_K)=o(K)`$.

The same inner product identifies a possible route to the remaining bound. With the cutoff $n\le k$ in both laws, choose the slot count under the two distributions proportional to $w_t(t!)^k$ and $w_t(t!)^{k+2}$. The missing uniform bound is exactly a positive lower bound on their affinity, the sum of square roots of the products of corresponding probabilities. A coupling making the slot counts agree with any fixed positive probability would suffice, since the matched mass at each size cannot exceed the geometric mean.

## Locating all indices that still need a bound

For a fixed $K$, the counts with $n\le K$ locate a list of at most $4(T_K-1)$ indices where a bound is needed. For each integer $j$ from $3$ through $K+3$ let $d_j$ maximize $w_t(t!)^j$, breaking ties toward larger $t$. Keep just

~~~math
           \mathcal I_K=\{4\le k\le K:d_{k-1}\ne d_{k+3}\}.
~~~

The maximizer is nondecreasing since larger $t$ have larger successive ratios. Each change affects at most four indices. Equivalently the list can be read from the upper envelope of the lines $\ln w_t+j\ln(t!)$ with $w_t>0$.

If $k$ is omitted, one size $d$ maximizes at both outer endpoints. At each $j=k,k+1,k+2$ a competitor $t>d$ has weight relative to $d$ at most $d!/t!\le 2^{-(t-d)}$, by comparison at $k+3$. A competitor $t<d$ similarly costs at most $2^{-(d-t)}$ by comparison at $k-1$. The whole sum is therefore at most three times the same maximizing term at each of the three orders. This gives $\widetilde R_k\le9$ and $R_k<10$ by the tail comparison.

Consequently (2) applies with $\max(C,10)$ in place of $C$ if we prove $R_k\le C$ only for $k\in\mathcal I_K$ with $k\ge k_0$. It even suffices to do this with the **same** $k_0,C$ for an unbounded sequence of $K$. For each input, take such a $K$ large enough to include its width in (2). The number of required indices through $K$ is thus at most $O((\ln K/\ln\ln K)^3)$ and their selection precedes the calculation of (1). It is enough to control the last change as shown below.

## Four adjacent tests suffice

One can reduce the list further by using **the same cutoff** $n\le K$ in all the moments. Put

~~~math
 \begin{aligned}
       L_i&=\sum_t w_t(t!)^i,\qquad
       v_i=L_{i+1}/L_i,\qquad
       B_i=\frac{L_i L_{i+2}}{L_{i+1}^2}=\frac{v_{i+1}}{v_i}.
 \end{aligned}
~~~

Use $d_i$ as above, now starting at $i=2$. We have $d_2=1$ since $n=2$ contributes at least $2^{-16}$ to size one and no larger size is possible there. The total contribution of $n\ge3$ at order two is at most $\sum_{n\ge3}2^{-4n^2+6n}<2^{-17}$.

If $d_K>1$, take the **last** $2\le j<K$ with $d_j<d_{j+1}$. Set

~~~math
      P_K=\max_{j-2\le i\le j+1} B_i .
~~~

If $d_K=1$ set $P_K=1$. Then

~~~math
   \boxed{\displaystyle d_K\le 4P_K^4 .}                               \tag{8}
~~~

In particular the following three statements are equivalent.

- Uniform exponential growth holds.
- $P_K$ is bounded.
- $\liminf_{K\to\infty}P_K<\infty$.

For a finite version, if $P_K\le C$, put $t=\lfloor4C^4\rfloor$. Then

~~~math
           |S(p,x)|\ge p^{1/(2t+3)}
      \quad\text{for every}\quad
           n\le K,\qquad 4n^2\le K\log_2(t+1).                        \tag{9}
~~~

To prove (8) consider any change from $a=d_j$ to $b=d_{j+1}>a$, and put $A=a!$, $B=b!$. At order $j-2$, the terms with size at most $a$ contribute at most $A$ to the weighted mean $v_{j-2}$ of the factorials. For sizes $l>a$, compare their numerator terms at $j-1$ to the single denominator term $w_a A^{j-2}$. Maximality at $j$ gives

~~~math
       v_{j-2}
           \le A\left(1+\sum_{l>a} A/l!\right)\le 2A .
~~~

At order $j+2$, maximality of size $b$ at $j+1$ bounds the total weight on smaller sizes by $w_b B^{j+2}\sum_{l<b}l!/B\le w_b B^{j+2}$. Thus at least half the probability lies on sizes at least $b$ and $v_{j+2}\ge B/2$. Both factorial sums were bounded by $\sum_{m\ge1}2^{-m}=1$. Consequently

~~~math
         \prod_{i=j-2}^{j+1} B_i
             =\frac{v_{j+2}}{v_{j-2}}\ge\frac{B}{4A}\ge\frac b4 .
~~~

At the last change $b=d_K$, proving (8). The argument allows ties and arbitrarily many skipped sizes.

Now $P_K\le C$ gives $d_K\le t$. If (9) failed, a quadruple of size $t+1$ at that width would give

~~~math
      2^{-4n^2}((t+1)!)^K
           \le w_{d_K}(d_K!)^K<(t!)^K ,
~~~

since the maximal term dominates each individual contribution and $w_{d_K}\le M_0<1$. This contradicts the width condition and proves (9). Thus a common bound along any unbounded sequence of cutoffs suffices. Conversely uniform growth bounds all sizes by some fixed $T$, in which case $1\le v_i\le T!$ and $P_K\le T!$ at every cutoff.

The index $j$ is selected from the counts, so four tests do not give a finite cutoff for the conjecture. In fact $d_K$ itself already gives (9) with $t=d_K$. The point of (8) is that a bound on the change of the mean over just four successive orderings, independent of the maximizing size, would control this size. No such uniform bound is proved here.

## A single ratio with step two

In fact just **three counts** suffice at each common cutoff. Keep the same $K$, $L_i$ and last change $j$ as above. Define

~~~math
 \boxed{\displaystyle
    H_K=\frac{L_{j-1} L_{j+3}}{L_{j+1}^2},\qquad
                        d_K\le 4H_K .}                                \tag{10}
~~~

Take $H_K=1$ when there is no change. Multiplying each $L_i$ by $2^{4K^2}$ makes the three counts integers without changing this ratio. In (9) it now suffices to assume $H_K\le C$ and take $t=\lfloor4C\rfloor$. In particular

~~~math
 \boxed{\displaystyle
    \liminf_{K\to\infty}H_K<\infty
      \quad\Longleftrightarrow\quad
     \exists c>0\ \ \forall(p,x)\quad |S(p,x)|\ge p^c .}              \tag{11}
~~~

Indeed a bound along a subsequence gives the claimed exponent by (9) with the new $t$, and bounded sizes give $H_K\le(T!)^2$ at all cutoffs.

Here is a direct proof of (10). At the change from $a$ to $b$ write $A=a!$, $B=b!$ as before. Sample the size $l$ with probabilities

~~~math
         p_l=w_l(l!)^{j+1}/L_{j+1},\qquad m=p_b=\max_l p_l .
~~~

The earlier maximum at $a$ gives $p_a/A\ge m/B$. For the random variable $X=l!$, we have $`H_K=\mathbb E X^2\,\mathbb E X^{-2}`$. The ordered pair of sizes $b,a$ in this product gives

~~~math
            H_K\ge m p_a(B/A)^2\ge m^2 B/A\ge m^2 b .
~~~

For $l\ne b$ let $c_l$ be the larger of $(l!/B)^2$ and $(B/l!)^2$. In the product of the two expectations keep just one ordering of each pair $`\{b,l\}`$, choosing the larger ratio. This gives $m\sum_{l\ne b}p_l c_l\le H_K$. By Cauchy–Schwarz and maximality of $m$,

~~~math
 \begin{aligned}
         (1-m)^2
            &\le\left(\sum_{l\ne b}p_l c_l\right)
                 \left(\sum_{l\ne b}p_l/c_l\right)
             \le H_K\sum_{l\ne b}1/c_l
             \le\frac{8H_K}{3b^2}.
 \end{aligned}
~~~

For the last step, on each side of $b$ the first inverse ratio is at most $1/b^2$ and every further step multiplies it by at most $1/4$. Combining the two bounds gives

~~~math
       1\le\sqrt{H_K/b}\left(1+\sqrt{8/(3b)}\right).
~~~

This proves (10) for $b\ge3$. For $b\le2$ use $H_K\ge1$. In particular a bound $H_K\le C$ for arbitrarily large cutoffs gives the explicit exponent $1/(2\lfloor4C\rfloor+3)$, even if the maximizing size skips many integers. Proving a finite bound on that subsequence remains open.
