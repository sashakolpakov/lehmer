# Joining paths and recovering the Abel limit at any decay speed

Use an odd prime $p$, $`n=\lceil\log_2p\rceil`$, a multiplier $x$ of order at least $n$, and the notation

~~~math
 A_t=\sum_{i=0}^{t-1}\{0,x^i\},\quad S_t=\ln |A_t|,\quad s=S_n/n,
 \quad D=(A_n-A_n)\cap x^{-n}(A_n-A_n),\quad k=|D|,\quad b=\ln k .
~~~

Let $T(y,z)$ on $D$ be the probability that the difference of two independent fair bits equals $y-xz$. Write $`P_l=\mathbf 1^{\mathsf T}T^l\mathbf 1/k`$ for survival from a uniform starting vertex, and use the [Abel transform](an-abel-transform-of-paths-in-one-prime-cycle.md) with $B=1+b$,

~~~math
                   F(\lambda)=\frac1B\sum_{l=0}^n P_l^{1/B}e^{-\lambda l/B}.
~~~

## An exact limiting test for failure of exponential growth

**Theorem.** Suppose $s\to0$ at any speed and

~~~math
                 b=o(S_n),\qquad 4S_n-S_{4n}=O(b).                    \tag{1}
~~~

Then, uniformly for $ls=O(b)$,

~~~math
              \ln P_l=-ls+o(b).
~~~

In particular for every fixed $\lambda\ge0$,

~~~math
       \boxed{\displaystyle sF(\lambda s)\longrightarrow
                  \frac1{1+\lambda},\qquad
                  -\ln\rho(T)\sim s.}                               \tag{2}
~~~

**If uniform exponential growth fails, there must be a sequence satisfying all these hypotheses.** We may require $n$ to be a power of two, $b\le(\ln n)^2$, $`4S_n-S_{4n}\le 4b`$, and $`\sqrt p<\mathop{\mathrm{ord}}_p(x)\le(p-1)/2`$.

Consequently uniform growth is equivalent to boundedness of $F(0)$ just on the inputs with those four explicit restrictions. It is also equivalent to keeping $\rho(T)$ bounded away from one on these inputs for sufficiently large $n$. The proof does not establish either bound.

## Joining two nonnegative kernels

All convolutions here use counting measure on $`\mathbb F_p`$. Write $`p_l(v)`$ for the probability of difference $v$ between two independent ordinary readings of $l$ fair bits. This function is nonnegative and positive definite, since it is an autocorrelation. Its maximum is $`p_l(0)=e^{-R_l}`$.

For a nonnegative matrix $K$ on the group let $m(K)$ denote its total mass. Consider matrices of the form

~~~math
                    K(y,z)=u(y)p_l(y-x^l z)v(z)                       \tag{3}
~~~

where $u,v$ are nonnegative positive definite functions supported in a common symmetric set $E$. Each such matrix and its transpose take nonnegative positive definite functions to nonnegative positive definite functions. Indeed the operations are multiplication, convolution and invertible dilation, preserving nonnegativity of both the function and its Fourier transform. The same holds for products of such matrices.

If $`K_1,K_2`$ are two such products, let $f,g$ be their column and row sums respectively. They are nonnegative, even and positive definite, by applying the operators to the constant one. Thus $`f*g`$ has its maximum at zero and support in $E+E$. It follows that

~~~math
             m(K_1K_2)=(f*g)(0)\ge
                          \frac{m(K_1)m(K_2)}{|E+E|}.                 \tag{4}
~~~

The logarithmic price per join is the log size of a single sumset. We use this inequality twice, with different choices of $E$.

## An upper bound on short survival from one longer collision count

Write $aD$ for the sum of $a$ copies of $D$. Take

~~~math
                 g=\frac{1_{2D}*1_{2D}}{k},\qquad E=4D .
~~~

We have $g\ge1$ on $D$ since each element of $D$ can be split off from any given element of $D$ leaving a difference in $2D$. Also $`g\le |2D|/k`$. In (3) take $u=v=g$. This time $K$ dominates $T^l$, extended by zero off $D^2$, since the endpoints fix the total of the digits.

Joining $q$ copies by (4), then bounding the intermediate weights by their supremum and summing the unrestricted middle vertices, gives

~~~math
     \frac{(k P_l)^q}{|8D|^{q-1}}\le m(K^q)
         \le |4D|^2 (|2D|/k)^{2q} e^{-R_{ql}} .                       \tag{5}
~~~

Indeed composing the kernels $`p_l(y-x^l z)`$ sums the independent successive blocks, giving $`p_{ql}(y-x^{ql}z)`$ exactly. The two exterior coordinates range over $4D$. By the [common orbit estimate (1)](a-common-orbit-in-the-two-block-overlap-at-every-prime.md#no-assumed-speed-of-decay) with zero delay, $`\ln|aD|=b+o(b)`$ for every fixed positive integer $a$ as $s\to0$. Taking logs in (5) yields

~~~math
                 \boxed{\ln P_l\le \frac{b-R_{ql}}q+o(b)}             \tag{6}
~~~

uniformly in both positive integers $q,l$. The error remains uniform because the number of joins cancels on division by $q$.

Assume first just $s\to0$ and $`b=o(S_n)`$. Then $`R_n\sim S_n`$. In fact the [volume estimate (4)](a-common-orbit-in-the-two-block-overlap-at-every-prime.md#a-volume-estimate-in-the-original-prime-cycle) gives $`X_n=S_n-nH_n\le(1+o(1))b`$, with $`H_n`$ the full fitted log measure. Here we use $`2S_n-S_{2n}\le b`$. The [peak estimate (1)](../2026-12-19/the-peak-pays-for-the-entire-excess-of-a-single-binary-reading.md) gives $`R_n\ge nH_n(1-O(e^{-c/H_n}))`$, since collision entropy dominates minus log maximum atom. Also $`R_n\le S_n`$.

For $1\le l$ with $ls=O(b)$ take $q=\lceil n/l\rceil$. Then $q\to\infty$, $n/q\sim l$ and $`R_{ql}\ge R_n`$ by contraction of the squared probability norm under further convolution of ordinary readings. Consequently (6) gives $`\ln P_l\le-ls+o(b)`$. The matching lower bound follows from (1) and [the gap argument (6) with its recovered increment](a-common-orbit-in-the-two-block-overlap-at-every-prime.md#recovering-one-copy-of-the-increment), using [the path count (3)](an-abel-transform-of-paths-in-one-prime-cycle.md#a-two-sided-bound-with-absolute-constants). The case $l=0$ is immediate. This proves the survival assertion and gives the transform limit by the [Abelian argument](an-abel-transform-of-paths-in-one-prime-cycle.md#abelian-and-tauberian-directions).

For the eigenvalue estimate one already has

~~~math
                 \frac{R_n-b}{n}\le -\ln\rho(T)\le\frac{R_n}n .        \tag{7}
~~~

The first bound follows by the maximum row sum of $T^n$. The second uses $`T^n(0,0)=e^{-R_n}`$. Every return of length $n$ stays in $D$ since at each cut both representations have length at most $n$. Repeat such returns to bound the spectral radius below. This proves the second part of (2), even without the second hypothesis of (1).

## A lower bound that can be iterated indefinitely

Fix $1\le l\le n$, set $t=n-l$ and let $a,a',c,c'$ be independent uniform elements of $`A_t`$. In (3) take

~~~math
          u(y)=e^{S_t}\Pr(-x^{-t}(a-a')=y),\qquad
          v(z)=e^{S_t}\Pr(c-c'=z).
~~~

These nonnegative positive definite functions are at most one. In (3), every contributing word between the indicated endpoints stays in $D$ by the [two outer blocks argument](binary-codes-separated-by-paths-in-the-two-block-overlap.md#an-inequality-for-every-distribution-of-words). Indeed the representations supplied by $a-a'$ and $c-c'$ extend to both sides of each cut, including the two endpoints. Thus $K\le T^l$ extended by zero. The functions $u,v$ may have larger supports, but the matrix is supported on $D^2$, which suffices to take $E=D$ in (4) since the proof there only needs support of the row and column sums.

By the same argument $m(K)$ is $`e^{2S_t}`$ times the collision probability of the concatenated reading with these uniform outer blocks and a fair middle word. Hence $`m(K)\ge e^{2S_t-S_{2n-l}}`$. Iterating (4) gives

~~~math
             kP_{ql}\ge \frac{\exp(q(2S_t-S_{2n-l}))}{|2D|^{q-1}},
       \qquad
             \boxed{\rho(T)^l\ge
                          \frac{\exp(2S_t-S_{2n-l})}{|2D|}.}          \tag{8}
~~~

The second estimate follows by taking $q$-th roots and passing to the limit in the entry-sum norm. The same product bound holds with different block lengths, multiplying the respective numerators and paying the same denominator at each join.

## Why the restricted inputs suffice

If growth fails, the [all-prime estimate (1)](../2026-12-19/the-full-small-measure-constant-for-binary-sums-at-every-prime.md) supplies nontorsion algebraic units of arbitrarily small positive log measure. Fix one such unit $\alpha$ of degree $d$ and log measure $`0<H<\min(1/100,(\ln2)/8)`$. In characteristic zero let $`Y_j`$ be the log number of binary readings at length $j$. Write $`b_j`$ for the log size of the corresponding set $D$ in characteristic zero at width $j$. If $\nu$ is the number of neutral conjugates, then

~~~math
            Y_j=jH+\nu\ln j+O_\alpha(1),\qquad
            b_j=\nu\ln j+O_\alpha(1).                                 \tag{9}
~~~

The first equality is the [fixed-unit count (1)](../2026-12-21/a-uniform-count-at-all-degrees-for-binary-sums-with-neutral-conjugates.md#the-number-of-distinct-sums). For the second use $`b_j\ge2Y_j-Y_{2j}`$ by the largest fiber argument. In each nonneutral embedding the positive or negative representation is bounded by a convergent geometric sum, and the neutral coordinates are bounded by $j$. Counting in the fixed embedding lattice gives the upper bound, for instance by enclosing the fundamental cells in the same box with each side enlarged by a fixed constant.

For $\nu>0$ we have $`b_{2n}/b_n\to1`$. For $\nu=0$ the actual sets are nested by padding both representations with zeros and have bounded size, so they eventually stabilize. In either case

~~~math
              4Y_n-Y_{4n}\le2b_n+b_{2n}\le4b_n
~~~

for all sufficiently large $n$. This uses the same largest fiber inequality twice.

At every sufficiently large $n$ there is an $n$-bit prime with a reduction $x$ of $\alpha$ in the indicated order range by the [fixed-source order estimate](../2026-12-15/ordinary-subset-sum-growth-through-orders-above-the-square-root.md#a-fixed-power-gain-for-each-algebraic-source). At every such prime the binary partitions through $4n$ agree, since $`d\ln(4n)+4nH<\ln p`$. Indeed any new equality would give a nonzero integer norm divisible by $p$ with log modulus at most the left side. The same test after clearing negative exponents preserves all comparisons defining the overlap at width $n$, so $`b=b_n`$. Consequently $`s=H+O_\alpha((\ln n)/n)`$.

Choose the fixed units successively with $H\to0$, and for each take $n$ sufficiently large to have $b\le(\ln n)^2$, $`b/S_n\le H`$ and $s\le2H$. We can use powers of two, or any unbounded prescribed set of bit lengths. Thus (1) holds along this sequence, and (2) yields unbounded $F(0)$ and $\rho(T)\to1$. In fact at each chosen width all primes with such a reduction work. In the other direction, if $s$ is bounded below, the [two-sided transform bound](an-abel-transform-of-paths-in-one-prime-cycle.md#a-two-sided-bound-with-absolute-constants) bounds $F(0)$. Also $`R_n\ge S_n/96`$ by the binary atom comparison, so (7) keeps $\rho(T)$ bounded away from one under the explicit size cutoff. This proves both equivalences.

## A finer estimate through the full length

At the [conditional leading scale](an-abel-transform-of-paths-in-one-prime-cycle.md#the-limiting-transform-at-the-leading-constant) $s\sim(9/4)(\ln\ln n/\ln n)^3$, let $H$ be the log measure of the lift there. Then

~~~math
 \boxed{\begin{aligned}
             \ln P_l&=-lH+o(b)=-ls+(l/n)b+o(b)
                                           &&(0\le l\le n),
             \\ -\ln\rho(T)&=H+o(b/n).
 \end{aligned}}                                                       \tag{10}
~~~

In fact for every fixed $C>0$ the survival formula holds uniformly for $0\le l\le Cn$ with the same $n$-width state set.

For $l\le n/2$, the [ordinary counts (5) and their proof](the-first-injective-shift-of-ordinary-subset-sum-differences.md#the-native-count-fixes-the-logarithmic-size) give $`S_{n-l}=(n-l)H+b+o(b)`$ and $`S_{2n-l}=(2n-l)H+b+o(b)`$ uniformly. The lower-bound threshold is $o(n)$ and the upper and norm bounds apply up to $2n$. Thus the mass lower bound for the kernel of length $l$ in (8) is $\exp(b-lH-o(b))$. Split any length up to $Cn$ into a bounded number of positive blocks of length at most $n/2$, taking the zero length separately. Join by (4) and use $`\ln|2D|=b+o(b)`$. This gives the lower bound in (10). Taking $l=\lfloor n/2\rfloor$ in (8) gives $-\ln\rho(T)\le H+o(b/n)$.

For the upper bound up to $ls\le b$ use the path profile above and $H\sim s$. At $ls\ge b$ through $Cn$, the [shorter trial argument for (6)](an-abel-transform-of-paths-in-one-prime-cycle.md#the-path-profile) gives $`R_l\ge lH+b-o(b)`$ with the following checks for the longer range. The norm test extends through $Cn$ for fixed $C$ since $d\ln(Cn)+CnH=o(n)$. The power basis bound gives $`S_l\le lH+b+o(b)`$, hence for the fitted polynomial at length $l$ with log measure $h\ge H$ we have $`S_l-lh=O(b)`$ and $`h\le S_l/l=O(s)`$. The fitted excess is $O(b)$ and the fitted degree is $o(b)$. The error $O(lh e^{-c/h})$ is $o(1)$ since $1/s$ grows faster than $\ln n$ at this scale. These are precisely the estimates needed in the shorter trial, retaining $H$ throughout. Now $`P_l\le k e^{-R_l}`$ proves the upper bound. Use $`S_n=nH+b+o(b)`$ to rewrite it.

Finally $`\rho(T)^l\le kP_l`$. Use $l=\lfloor Cn\rfloor$ to obtain $\limsup (H+\ln\rho(T))n/b\le1/C$ for every fixed $C$. Let $C$ increase to complete (10).
