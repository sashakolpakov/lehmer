# Choosing the spacing by repeated addition and counting every fiber

## A finite test and its generating function

At an $n$-bit prime $p$, take $x$ of order at least $n$. Write

```math
     Y=\sum_{i=0}^{n-1}\{0,x^i\},\qquad S=\ln |Y|,\qquad
     s=S/n,\qquad \lambda=\ln p,\qquad K=\lambda/S .
```

Start with $Y$ and replace the current set by its sum with itself. Stop when it has at least $`|Y|^2`$ elements. Thus $a$ is the first positive integer satisfying

```math
         |2^a\cdot Y|\ge |Y|^2,\qquad
          b\cdot Y=\underbrace{Y+\cdots+Y}_{b\ \text{copies}} .
```

If $2S\le\lambda$ this happens by $a=n$ since $0,1\in Y$. Otherwise set $a=1$. Put $q=2^a$. Now use **scalar multiplication** by $q$ in the prime field. Count the largest number of representations of any residue,

```math
    R_k=\max_y\#\left\{(u_0,\ldots,u_{k-1})\in Y^k:
                      \sum_{i=0}^{k-1}q^i u_i=y\right\}.
```

Each digit ranges over the distinct elements of $Y$. At $n=2^j$ minimize $`|Y|`$ over all eligible pairs $(p,x)$. Define for any fixed integer $k\ge2$

```math
  B_{k,j}=\max_{\text{minimizing pairs}}\frac{\ln R_k}{kS},
               \qquad G_k(z)=\sum_{j\ge2}B_{k,j}z^j,\quad 0\lt z<1 .
```

**Dichotomy.** If uniform exponential growth fails, every fixed $k$ satisfies

```math
    \boxed{\displaystyle
        \sum_{j\le J,\ j\ge2} B_{k,j}\ll_k (\ln(2J))^2,\qquad
        G_k(z)\ll_k\left(1+\ln\frac1{1-z}\right)^2 .}                 \tag{1}
```

If uniform growth holds, some fixed $k$ has $`B_{k,j}\ge1/2`$ for all sufficiently large $j$, so $`G_k(z)\asymp (1-z)^{-1}`$ near one. Thus to prove growth it would suffice to make the ratio of $`G_k(z)`$ to the squared logarithm unbounded for one fixed $k$. There is no deletion or sorting of indices in this test.

The easier implication follows from $`R_k\ge e^{kS-\lambda}`$ and bounded $K$ under growth. We prove (1) by controlling all $k$ simultaneously, including $k$ close to $K$. The new spacing lets us do this even when the usual embedding bound $d\ln n$ for a degree $d$ lift is too large.

## A uniform bound for the representation counts

Let $`h_n`$ be the smallest positive log Mahler measure of a unit through degree $n$. There is a sufficiently small absolute $\eta>0$ such that whenever $s$ is small and $`s\le(1+\eta)h_n`$, at **every** eligible input,

```math
  0\le\ln R_k-(kS-\lambda)_+
      \ll \min(k,K)\,n(s-h_n)\frac{s^{1/3}}{\ln(1/s)}
               \qquad(k\ge1).                                       \tag{2}
```

Put $L=\ln(1/s)$. By the [lift at the original prime](a-totient-obstruction-at-minimizing-multipliers.md#the-degrees-of-all-the-possible-factors) there is a nontorsion unit $\beta$ of degree $`d<n`$ reducing to $x$ with native binary set $A$ of log size $S'$ satisfying $S\le S'\le S+O(ne^{-c/s})$. Put $H=\ln M(\beta)$, $X=S'-nH$ and $E=Xs^{1/3}/L$. Then $`S'/n\le(1+2\eta)h_n`$ for small $s$. In particular $`H\ge h_n`$ and $X>0$ by the [short excess estimates (6)](a-larger-range-for-the-box-of-middle-powers.md#fitting-this-width-inside-a-word-of-small-excess).

Write $`Z_m`$ for the volume of the zonotope $`\sum_{i<m}[0,1]\beta^i`$ in the power basis of $O=\mathbb Z[\beta]$. By [the proof of the volume comparison (4)](the-ambiguity-of-the-first-digit-at-the-exact-spacing.md#volume-at-the-minimizing-unit),

```math
                         d+|\ln Z_{n+d}-S'|\ll E .                   \tag{3}
```

Indeed the proof there only uses the native rate bound, the first two estimates of the cited (6) and $X\le 2\eta nH$. The count at $n+d$ exceeds $S'$ in logarithm by at most $d\ln2$. No agreement of the native and modular partitions is required.

### Allowing an arbitrary digit range in an ideal

For every nonzero ideal $I$ of $O$ of log index $\mu$ and integer $b\ge1$,

```math
      \ln |(b\cdot A-b\cdot A)\cap I|
                  \le (S'+d\ln b-\mu)_++O(E).                       \tag{4}
```

Here is the scaling argument. Use the [Lewis metric and its two contractions](the-distribution-of-binary-sums-in-every-ideal-at-the-determinant-crossing.md#the-two-contractions) at widths $n$ through $n+d$. In that notation $`D_{n+d}\le\ln Z_{n+d}`$, and signed differences in (4) have norm at most $b\sqrt d$ at width $n$. Apply the [sublattice argument](the-distribution-of-binary-sums-in-every-ideal-at-the-determinant-crossing.md#a-single-scale-for-all-sublattices-of-the-ideal) to the lattice $I/b$ in the same metric. Both the identity and multiplication by $\beta$ still preserve this lattice and its log covolume in the power basis is $\mu-d\ln b$. In detail, after multiplying the norm by

```math
          c=\exp\big((D_{n+d}-\mu+d\ln b)_+/d\big),
```

every sublattice at width $n$ has covolume at least one. Otherwise the greatest-rank minimizers at the later widths contain the successive multiples of a single nonzero element, hence give the full lattice at $n+d$, where its scaled covolume is at least one. Dividing each difference by $b$ gives a point of scaled norm at most $c\sqrt d$. The same weakly stable Gaussian estimate and Poisson comparison bound their number by $c^d\exp(O(d))$. This proves (4) by (3).

For $I$ the kernel of reduction to $`\mathbb F_p`$ and $b=1$, (4) gives $S'-S\ll E$ by subtracting one point from each fiber, since $`S'<\lambda`$. It follows that

```math
                 X\le n(s-h_n)+O(E),\qquad
                         E\ll n(s-h_n)s^{1/3}/L                      \tag{5}
```

by absorption. In particular $`s\ge h_n`$ here.

### Locating the spacing

For all integers $b\ge1$ one has

```math
     \ln|b\cdot A|=S'+d\ln b+O(E),\qquad
     \ln|b\cdot Y|=\min(S+d\ln b,\lambda)+O(E).                       \tag{6}
```

For the native upper bound, take $I=O$ in (4). For the lower bound put $r=\lfloor(b+1)/2\rfloor$. The translates $u+[0,1)^d$ for $u\in A$ are disjoint. Dilating their union by $r$ multiplies its volume by $r^d$. The result is contained in

```math
                    (b\cdot A)+[0,1)^d .
```

Indeed $ru$ uses $r$ summands, and the integer parts of the coordinates in $[0,r)^d$ require at most $r-1$ further summands since $`\{0,1\}^d\subset A`$ in the power basis. Thus $`|b\cdot A|\ge r^d|A|`$. This proves the first equality. For the second use (4) on the kernel of reduction and $S'=S+O(E)$.

Since $`2S<\lambda`$ by a margin much larger than $E$, use (6) with $b=q$ and $q/2$. The two inequalities defining the **first** crossing imply

```math
                           d\ln q=S+O(E).                             \tag{7}
```

### Recovering the digits

Choose exactly one lift in $A$ for each element of $Y$, once and for all. Consider first a fixed native value of the sum of $k$ such digits with weights $q^i$. The first digit is determined modulo $qO$. By (4) with $b=1$, $\mu=d\ln q$, and (7), there are at most $\exp(O(E))$ choices. Subtract the chosen digit and divide by $q$. The same argument recovers the entire tuple up to $\exp(O(kE))$ choices.

All possible native values belong to $b\cdot A$ with $b=1+q+\cdots+q^{k-1}\le2q^{k-1}$. For a given residue their number has logarithm at most

```math
              (S'+d\ln b-\lambda)_++O(E)
                   \le (kS-\lambda)_++O(kE)
```

by (4) and (7). This proves (2) through $k=\lceil K\rceil$. After this point, condition on all the later digits. This costs at most $S$ per extra digit in log multiplicity, exactly the increase of $`(kS-\lambda)_+`$. The lower bound in (2) is pigeonhole counting. This proves (2) using (5).

## The full Abel curve

Draw independent uniform digits $`U_i`$ from $Y$ and put

```math
 W_k=\sum_{i\lt k}q^i U_i,\qquad
 c_i=\frac{H(U_0\mid W_{i+1})}{S},\qquad
 A(r)=(1-r)\sum_{i\ge0} c_i r^i,\quad 0\lt r<1 ,
```

with $H(\cdot)$ Shannon entropy. By the [Abel identity (6)](from-two-disjoint-binary-shifts-to-the-first-repeated-sum.md#an-exact-abel-identity), $`c_i`$ is the distribution function of an integer $N$ of mean $K$ and $A(r)=\mathbb E r^N$. Let $`N_0`$ have mean $K$ on the adjacent integers $\lfloor K\rfloor,\lceil K\rceil$, a point mass when $K$ is integral. Under the same hypotheses as (2),

```math
  \boxed{\displaystyle
   \frac{W_1(N,N_0)}{K}+
        \sup_{0\lt r<1}|A(r)-\mathbb E r^{N_0}|
             \ll \frac{s-h_n}{s}\frac{s^{1/3}}{L}.}                   \tag{8}
```

Indeed the largest atom of $`W_k`$ is $`R_k e^{-kS}`$. Thus $`H(W_k)\ge\min(kS,\lambda)-O(\min(k,K)E)`$. Since $`H(W_k)/S=\mathbb E\min(k,N)`$, taking both neighboring integers bounds the expected distance of $N$ to their interval by $O(KE/S)$. Clip to that interval and then correct the mean. The second transportation cost is at most the first, giving the bound for $`W_1`$, the least mean absolute distance over couplings. As in [the coupling at the exact spacing](the-ambiguity-of-the-first-digit-at-the-exact-spacing.md#the-entire-abel-curve-at-the-original-spacing), $`N<K/2`$ has probability $O(E/S)$ and on $[K/2,\infty)$ the derivative of $r^x$ is bounded uniformly by $2/(eK)$. Now apply (5).

In particular the reference curve at $r=\exp(-u/K)$ tends to $e^{-u}$ for each fixed $u>0$ as $s\to0$. Estimate (8) has no rounding error and uses every $r$ simultaneously.

## Summing over all indices

Under failure put $`b_j=h_{2^j}`$, $`t_j=\lceil7\log_2 j\rceil`$ and let $`s_j`$ denote the minimizing rate at the original prime width. By [the rate comparison](the-first-binary-prefix-at-three-halves-of-the-final-rate.md#the-regular-indices),

```math
       b_j\le s_j\le b_{j-t_j}+O(j^{-6}),\qquad
               b_j\gg (\ln j/j)^3,\qquad b_j\to0 .
```

The number of indices $2\le j\le J$ with $`s_j>(1+\eta)b_j`$ is $O((\ln(2J))^2)$. Indeed each sufficiently late such index costs at least a positive constant in $`\ln(b_{j-t_j}/b_j)`$. Every one-step log decrease appears $O(\ln(2J))$ times through $J$, and their sum is $O(\ln(2J))$.

For each $j\ge2$ let $`D_j`$ be the maximum over minimizing pairs of the left side of (8) plus

```math
              \sup_{k\ge1}\frac{\ln R_k-(kS-\lambda)_+}{S\min(k,K)} .
```

At the remaining sufficiently late indices, (2) and (8) give

```math
         D_j\ll(s_j-b_j)s_j^{-2/3}
              \ll b_{j-t_j}^{1/3}-b_j^{1/3}+j^{-2}.
```

Consequently the sum over these indices of $`D_j/\ln j`$ converges by telescoping. At the other indices $`D_j\le4`$ by the mean bound, the range of the curves and $`R_k\le |Y|^k`$. This proves $`\sum_{2\le j\le J}D_j\ll(\ln(2J))^2`$ without omitting any indices. Every fixed $k$ is eventually below $K$ at all minimizing pairs, so $`B_{k,j}\le D_j`$ eventually.

Finally $`G_k(z)`$ equals $(1-z)$ times the generating function of its partial sums. The geometric average of $(\ln(2+J))^2$ is $O((1+\ln(1/(1-z)))^2)$, for example by $\ln(2+J)\le\ln(2/(1-z))+(1-z)J$ and the second moment of a geometric law. This proves (1).

The missing estimate is a lower bound producing enough representations for one fixed number of digits. The upper estimates in the slow-growth case still allow $`G_k`$ to stay below the squared logarithm for every fixed $k$.

## A lower bound with an exponent tending to zero

There is a smaller sufficient target than a fixed positive fraction of $S$ in the exponent. Put

```math
       M_{k,j}=\max_{\text{minimizing pairs}}R_k,\qquad
       m_j=|Y|\quad\text{at the minimum}.
```

**Uniform exponential growth is equivalent to the existence of fixed $k\ge2$ and $c>0$ with**

```math
              M_{k,j}\ge m_j^{\,c/(j\ln\ln j)}                       \tag{9}
```

on a set of $j\ge3$ of positive lower density. In fact it suffices that the set have divergent sum of $1/(j\ln j\ln\ln j)$.

To see this, under failure use the stronger estimate in the proof of (1). For every fixed $k$,

```math
       \sum_{j\ge3}\min\left\{
          \frac{B_{k,j}}{\ln j},\frac1{(\ln j)^3}
                             \right\}<\infty .                        \tag{10}
```

Indeed on the good indices this follows from summability of $`D_j/\ln j`$ and eventual $k\le K$. The others have counting function $O((\ln(2J))^2)$, so the second weight is summable there by partial summation. Whenever (9) holds, the summand is at least $c/(k j\ln j\ln\ln j)$ for sufficiently large $j$. This proves sufficiency, since the latter weights have divergent sum on any set of positive lower density by partial summation. Conversely uniform growth gives $`M_{k,j}\ge m_j^{k/2}`$ eventually for large fixed $k$.

There is also a test with a sum of nonnegative terms at the same threshold. At each pair put $`e_p(t)=\exp(2\pi i t/p)`$ and form

```math
   C_k=\frac{1}{p |Y|^k}\sum_{\xi\in\mathbb F_p}
               \prod_{i=0}^{k-1}\left|
                    \sum_{y\in Y} e_p(\xi q^i y)
                                  \right|^2 .
```

The maximum of $`C_k`$ over the minimizing pairs may replace $`M_{k,j}`$ in (9). Indeed orthogonality gives $`C_k=\sum_y r_k(y)^2/|Y|^k`$, where $`r_k(y)`$ is the representation count at $y$. Thus $`1\le C_k\le R_k`$, while the zero frequency alone gives $`C_k\ge |Y|^k/p`$, sufficient in the growth case. The contribution of identical tuples in the representation formula is exactly one. Proving (9) for either statistic remains open.
