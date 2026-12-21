# A logarithmic window for the curvature of ordinary collisions

The drop in the collision entropy increment has a direct interpretation as a correlation between two binary matches. At reductions of any fixed nontorsion algebraic unit, on a density-one set of primes, we locate a positive drop of order at least $1/\ln\ln p$ within $O(\ln\ln p)$ positions of the collision time. The leading constant in the lower bound depends only on the limiting collision rate. The degree and the neutral conjugates affect how far we have to look for it.

This is a different observable from the [drop in first-bit information](../2026-12-18/an-exponentially-narrow-first-bit-transition.md), where the window obtained from a central limit theorem is of order $\sqrt{\ln p}$ for fixed positive limiting variance. Here the two words are sampled **conditionally on agreement**.

## Three consecutive counts

For an odd prime $p$ and $x\ne0\bmod p$ write $b=\ln p$ and $n=\lceil\log_2p\rceil$. Let $C_j$ be the probability that two independent fair binary words of length $j$ have equal sums on $1,x,\ldots,x^{j-1}$, with $C_0=1$. Put

~~~math
 K_j=-\ln C_j,\qquad R_j=b-K_j,\qquad
 g_j=K_j-K_{j-1},\qquad
 D_j=\ln\frac{C_{j-1}C_{j+1}}{C_j^2}=g_j-g_{j+1}\quad(j\ge1).
~~~

For two words of length $j+1$ conditioned to agree in sum, let $U,V$ indicate a match of the first and last bits respectively. Because all shorter consecutive lists differ from the initial list only by dilation,

~~~math
   \Pr(U=1)=\Pr(V=1)=\frac{C_j}{2C_{j+1}},\qquad
   \Pr(U=V=1)=\frac{C_{j-1}}{4C_{j+1}},\qquad
   \frac{\Pr(U=V=1)}{\Pr(U=1)\Pr(V=1)}=e^{D_j}.
~~~

Thus $e^{D_j}$ is rational. We do not assume that every $D_j$ is positive.

**Theorem.** Fix a nontorsion algebraic unit $\beta$. Use a superscript $`*`$ for exact equality at $\beta$, and let $`J=\lim K_j^*/j`$. On a set of primes of density one, simultaneously at every root $x$ of its minimal polynomial modulo $p$, some $j$ satisfies

~~~math
 \boxed{\displaystyle
        j=b/J+O_\beta(\ln b),\qquad
        0\le R_j\le (1+o(1))\ln b,\qquad
        D_j\ge (1-o(1))\frac{J^2}{2\ln b}.}                         \tag{1}
~~~

There is also an estimate on the sum of the positive drops. For each fixed $A>1$, there is an interval of at most $(A+o(1))(\ln b)/J$ consecutive indices in the same range of $j,R_j$ on which

~~~math
                     \sum (D_j)_+\ge (1-1/A-o(1))J .                 \tag{2}
~~~

The index in (1) can depend on the root. The interval in (2) can be chosen in common throughout the dyad. The estimates hold outside $o(X/\ln X)$ primes per dyad $[X,2X)$. Here and below the unit is fixed before taking this limit.

## The length of the shorter block controls the error

Separate returns on disjoint blocks give subadditivity of $`K_j^*`$ and hence existence of $`J=\inf_{j\ge1}K_j^*/j`$. Also $0<J\le\ln 2$. For positivity take a conjugate outside the unit circle and then a stride on which its modulus raised to the stride exceeds two. All subset sums of the selected positions are distinct by the largest term bound. Adding other independent bits cannot increase the collision probability, by convexity of the squared two-norm. The same monotonicity and the option of a match on the next bit show $`0\le g_j,g_j^*\le\ln2`$.

For every $m,l\ge1$ we have

~~~math
   0\le K_m^*+K_l^*-K_{m+l}^*
                     \le O_\beta(1)+s\ln\min(m,l),                   \tag{3}
~~~

where $s$ is the number of neutral conjugates, counting both members of a complex pair. In fact write $Z_m,Z_l'$ for independent differences of two words of the indicated lengths, read at $\beta$. A return requires $u=Z_l'=-\beta^{-m}Z_m$. At a conjugate of modulus below one use the first expression for $u$, and above one use the second. Each gives a bound depending only on that conjugate by summing a geometric progression. At modulus one use both expressions to bound the magnitude by $\min(m,l)$. The number of possible $u$ is $O_\beta(\min(m,l)^s)$ by packing disjoint balls of fixed radius in the embedding lattice of $\mathbb Z[\beta]$. Each value costs at most $`C_m^* C_l^*`$ by independence and Cauchy–Schwarz for the probability of a prescribed difference. This proves (3).

Summing (3) for equal blocks of sizes $2^i l$ with weights $2^{-i-1}$ gives $`K_l^*=lJ+O_\beta(\ln(2l))`$. In particular **at every starting length** $m$,

~~~math
        K_{m+l}^*-K_m^*=lJ+O_\beta(\ln(2l)).                          \tag{4}
~~~

The error here depends on $l$ even if $m$ is much larger. The [weighted packing estimate](the-hamming-bias-controls-every-shorter-collision-rate.md#the-overlap-of-two-blocks) gives a smaller error for equal lengths.

## Where to compare the two counts

Take $B=\ln X$, $q=\ln B$, $a=q+3\ln q$. Choose $t$ to be the first index with $`K_t^*\ge B-a`$, and take $l=\lfloor\sqrt q\rfloor$. Thus

~~~math
      B-a\le K_t^*\le B-a+\ln2,\qquad t=B/J+O_\beta(q).
~~~

By (4), select $v$ between $t-l+1$ and $t$ with $`g_v^*\ge J-o(1)`$. The choice is independent of the prime and root. At each width $i=v-1,v$, we have

~~~math
        \sum_{X\le p<2X}\ \sum_x(C_i-C_i^*)=O_\beta(1),             \tag{5}
~~~

where the inner sum runs over reducing roots. Indeed each unequal pair of exact values can coalesce only above a prime dividing the nonzero norm of their difference, at most $i^{\deg\beta}M(\beta)^{i-1}$ in absolute value. This allows $O_\beta(1)$ primes in the dyad and at most $\deg\beta$ roots per prime. Average over the words. This is the [norm argument for extra collisions](../2026-12-18/a-square-root-window-for-the-first-bit-at-reducing-primes.md#reduction-clips-the-information-at-the-log-prime) applied at two widths.

Discard the $O_\beta(X/(Bq))$ primes where either excess exceeds $Bq/X$ at any root. At both widths $`C_i^*\ge Bq^3/(2X)`$, so $`0\le K_i^*-K_i\ll q^{-2}`$. The chosen $v$ now satisfies

~~~math
          g_v\ge J-o(1),\qquad
          0\le R_v\le b-K_{t-l}^*+O(q^{-2})\le (1+o(1))q.                        \tag{6}
~~~

The second conclusion uses the upper bound $\ln2$ for an increment. Only the two fixed widths have been transferred. There is no factor proportional to the length of the window in the exceptional prime count.

## A finite Tauberian estimate

For any $v,u\ge1$ let $D$ be the maximum of $D_j$ for $v\le j<v+u$. Since $R_{v+u}\ge0$,

~~~math
            R_v\ge\sum_{i=1}^u g_{v+i}
                          \ge u g_v-\tfrac12 u(u+1) D .              \tag{7}
~~~

Indeed the coefficient of each $D_{v+i}$ in the loss from $u g_v$ is $u-i$ for $0\le i<u$. This uses the signed differences directly. With $u=\lceil 2q/J\rceil$, (6) and (7) give (1) because $R_j$ decreases weakly and $q=\ln b+o(1)$. For (2) take $u=\lceil A q/J\rceil$. Some $g_{v+i}$ with $1\le i\le u$ is at most $R_v/u$. Sum the drops up to that point.

## A finite test on a prescribed interval

Call $x$ tested if its order is at least $n$ and two different subsets of the first $r=\lceil(\log_2 n)/4\rceil$ powers agree. The following statement is equivalent to uniform exponential growth of ordinary subset sums for **all** orders at least $n$.

For some fixed sufficiently large integer $L$, on a density-one set of primes, at every sufficiently large such prime and every tested $x$, require

~~~math
 \boxed{\displaystyle
        \frac{C_{j-1}C_{j+1}}{C_j^2}
               \le 1+\frac{1}{40 L^2 r}
           \qquad (Ln\le j\le 2Ln).}                                \tag{8}
~~~

One can restrict (8) further to indices satisfying $p C_j\le n^2$. It is enough to have the bound outside $o(2^n/n)$ exceptions among the $n$-bit primes for an unbounded set of $n$. The comparison uses three counts of pairs of subsets and integer arithmetic.

### A violation if growth fails

Under failure of growth, the [power and relative norm construction](../2026-12-18/an-exponentially-narrow-first-bit-transition.md#one-explicit-integer-test) gives nontorsion units with log measure in every open subinterval of the positive real axis. Choose a fixed one with

~~~math
             0.8\,(\ln2)/L\lt H=\ln M(\beta)<0.9\,(\ln2)/L .
~~~

The [Gaussian collision lower bound](a-truncated-gaussian-bound-for-each-new-phase-and-ordinary-binary-atoms.md#ordinary-powers-and-their-largest-fiber) and the embedding count give $H-O(\sqrt H e^{-\pi^2/(8H)})\le J\le H$. Thus $`0.75\,(\ln2)/L<J<(\ln2)/L`$ for all sufficiently large fixed $L$. Since $J<\ln2$, some fixed pair of distinct ordinary words agrees at $\beta$. All reductions pass the short collision requirement eventually.

There are $\gg_\beta X/\ln X$ primes per sufficiently large dyad with reducing roots of order at least $n$. Use the [degree-one prime estimate and exclusion of small orders](the-total-log-excess-of-ordinary-binary-collisions-in-a-prime-cycle.md#the-estimate). On all but $o(X/\ln X)$ of these primes, (1) gives $Ln\le j\le2Ln$ and $pC_j\le n^2$. Moreover

~~~math
       L^2 r(e^{D_j}-1)
         \ge (1-o(1))\frac{(0.75)^2\ln2}{8}>\frac1{40}.
~~~

This violates (8) in every sufficiently large dyad. Taking $J$ closer to $(\ln2)/L$ from below allows any fixed constant less than $(\ln2)/8$ in place of $1/40$ for sufficiently large $L$.

### An upper bound under growth

Suppose uniform growth holds. Then $H\ge h>0$ for every nontorsion algebraic unit by [reduction and the embedding bound](../2026-12-18/a-square-root-window-for-the-first-bit-at-reducing-primes.md#when-exponential-growth-holds). Take $m=\lfloor Ln/3\rfloor$ with $L$ sufficiently large in terms of $h$.

A tested $x$ is a root of a monic irreducible unit factor $P$ of a signed polynomial of width at most $r$, after trimming zeros. It is nontorsion, since the degree of a cyclotomic polynomial vanishing at $x$ would be at least $\sqrt{n/2}$ by the order condition. There are at most $r3^r$ possible factors. Write $d=\deg P\le r$. We have $M(P)\le\sqrt r$ by Parseval and Jensen, so $`\|P\|_1\le 2^d\sqrt r`$ by multiplication of the linear factors.

By the [simultaneous norm bound (5)](../2026-12-18/a-square-root-window-for-the-first-bit-at-reducing-primes.md#reduction-clips-the-information-at-the-log-prime), the excess $`C_m-C_m^*`$ at each such root is at most $n^{10}/p$ outside $o(2^n/n)$ primes. Here exact equality refers to a root of $P$ in characteristic zero. Since $`K_m^*\ge m\Phi_{\pi^2}(h)`$ by the Gaussian lower bound, take $L$ large enough that $p C_m\le 1+n^{10}$ there.

We also have, after discarding another $o(2^n/n)$ primes, for every nonzero $\xi\bmod p$,

~~~math
         \sum_{i\lt m}\left\|\frac{\xi x^i}{p}\right\|^2>n^{1/4},       \tag{9}
~~~

where the bars denote distance from an integer. Here is a short version of the [carry separation argument](../2026-12-09/shannon-time-mixing-at-reductions-of-a-fixed-algebraic-integer.md#counting-equal-carry-patterns-across-primes) with varying degree. Fix $P$ and write $y_i$ for the centered representatives of the turns. The $m-d$ entries of $P(S)y$, with $S$ the forward shift, are integers. For a violation of (9) the sum of their squares is at most

~~~math
                 \|P\|_1^2 n^{1/4}\ll r n^{3/4}.
~~~

There are $\exp(o(n))$ such strings, by choosing their nonzero positions and values. Each string can occur at at most one prime for this $P$.

Indeed, from two distinct primes $p,p'$ subtract the two records to get $z=y-y'$ with $P(S)z=0$. Let $\beta$ be a root of $P$, write $Q(T)=P(T)/(T-\beta)$ and put $u_i=(Q(S)z)_i$ for $0\le i\le m-d$. Then $u_i=\beta^i u_0$. At every embedding, $|u_i|\le 2^{d-1}\sqrt r$ since $|z_i|\le1$ and the coefficient bound applies also to the product omitting one root. Further,

~~~math
                 0<\left|N_{\mathbb Q(\beta)/\mathbb Q}(u_0)\right|
                                 \quad\text{and}\quad
                 \left|N_{\mathbb Q(\beta)/\mathbb Q}(u_0)\right|
                                    \ge 1/(pp').
~~~

To see this, $pp'u_0$ is integral. The primes are unramified and prime to the power basis index, since the nonzero discriminant has log magnitude $O(r^2+r\ln r)=o(n)$ by bounding the root differences. At primes above $p$ its reduction is $p'\xi Q(x)$, where $\beta$ in $Q$ is reduced at that prime. This vanishes unless $\beta$ reduces to $x$, in which case $Q(x)=P'(x)\ne0$. There is exactly one such prime ideal, of norm $p$, by factoring the separable polynomial in the power basis modulo $p$. The same statement holds over $p'$. Taking norms gives the claim.

Bounding the embeddings at $i=0$ and $i=m-d$ now gives

~~~math
       e^{(m-d)h}\le M(P)^{m-d}
                         \le pp'(2^{d-1}\sqrt r)^d .
~~~

This is impossible for sufficiently large $L$ in terms of $h$. The union of all exceptional strings and factors thus costs only $\exp(o(n))$ primes, proving (9).

Finally put $W(\xi)=\prod_{i<m}\cos^2(\pi \xi x^i/p)$. Fourier inversion and (9) give

~~~math
       p C_{2m}-1
          =\sum_{\xi\ne0}W(\xi)W(x^m\xi)
          \le e^{-\pi^2 n^{1/4}}\,(p C_m-1)
          \le n^{10}e^{-\pi^2 n^{1/4}}.
~~~

For $j\ge Ln$ we have $D_j\le g_j\le R_{j-1}\le R_{2m}$, proving (8).

The unresolved part is an upper bound on the positive correlation in (8) independent of a lower bound for $H$. Inequality (7) shows why a signed average over many more positions may miss the required drop.

## A common length across many primes

There is a version of the test with a much larger allowed ratio. It only compares lengths on a sparse grid. The set of exceptional primes can be different at each grid point.

With $n,r,L$ and the tested multipliers as in (8), put

~~~math
                m=Lr,\qquad u=12m,\qquad
                \mathcal I_n=[Ln,2Ln]\cap m\mathbb Z.
~~~

For each $j\in\mathcal I_n$ count the $n$-bit primes admitting a tested multiplier at which **both**

~~~math
       n\le p C_j\le n^2,\qquad
       \frac{C_{j-u}C_{j+u}}{C_j^2}> n                               \tag{10}
~~~

hold. Denote the count by $N_n(j)$. Uniform growth is equivalent to the following estimate for some sufficiently large fixed integer $L$,

~~~math
      \boxed{\displaystyle
          \liminf_{n\to\infty}\frac{n}{2^n}
                  \max_{j\in\mathcal I_n} N_n(j)=0.}                 \tag{11}
~~~

The ratio is the joint probability of matches on the first and last blocks of $u$ sites divided by the product of the two probabilities, for a pair of words of length $j+u$ conditioned to agree in sum. The two blocks are disjoint for large $n$. This interpretation follows by removing the matched positions at each end.

Under growth, the bound on $p C_{2\lfloor Ln/3\rfloor}$ in the proof of (8) excludes even the first condition in (10) outside $o(2^n/n)$ primes, simultaneously at all grid points.

If growth fails, fix the same unit as in the proof of (8), and use $X=2^{n-1}$, $q=\ln\ln X$ and the same $t$ as before. Take the single grid point $j=m\lfloor t/m\rfloor$. This lies in $\mathcal I_n$ for all sufficiently large $n$ since $J$ is strictly inside the chosen interval and $m=o(n)$. Compare the counts at this one deterministic width by (5). Since $j\le t$ the same lower bound on $`C_j^*`$ applies, so $`K_j=K_j^*+o(1)`$ simultaneously at all reductions off $o(X/\ln X)$ primes.

Now $`R_j\ge b-K_t^*\ge q+3\ln q-O(1)>\ln n`$ eventually. By (4) and $0\le t-j<m$,

~~~math
         R_j\le q+Jm+o(q)\le (1+0.9/4+o(1))\ln n .
~~~

At the shorter width use just $`K_{j-u}\le K_{j-u}^*`$ and at the longer width use $K_{j+u}\le b$. Thus

~~~math
 \begin{aligned}
      \ln\frac{C_{j-u}C_{j+u}}{C_j^2}
           &\ge K_j^*-K_{j-u}^*-R_j-o(1)
            \ge (u-m)J-q-o(q)
        \\ &\ge\left(\frac{33}{16}-1-o(1)\right)\ln n>\ln n .
 \end{aligned}
~~~

Here $m\sim L(\ln n)/(4\ln2)$ and $\ln u=o(q)$, so the error in (4) is negligible. Every reducing prime with an eligible root outside the exceptional set therefore contributes to $N_n(j)$. These give $\gg_\beta 2^n/n$ primes at **one common grid point**, contradicting (11).

This leaves a prime-counting inequality. A proof of (11) can treat each fixed grid point separately with a uniform bound. There is no loss for taking a union over the grid.
