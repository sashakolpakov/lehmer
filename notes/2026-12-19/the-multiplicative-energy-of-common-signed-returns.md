# The multiplicative energy of common signed returns

We recover the drop in the minimum binary rate from growth under multiplication of one finite set. The part lost to multiplicative collisions has lower order in partial sums and in the radial limit of the generating function, even through steep decreases.

## The finite experiment

For each sufficiently large integer $w$ minimize the size of

~~~math
 A=\left\{\sum_{i=0}^{w-1}\epsilon_i x^i:
                        \epsilon_i\in\{0,1\}\right\}
~~~

over primes $p$ of bit length $w^2$ and multipliers $x$ modulo $p$ of order at least $w^2$. Choose any minimizer. Form the intersection using the same word at every start,

~~~math
 D=\bigcap_{i=0}^w x^i\cdot(A-A),\qquad
 D^*=D\setminus\{0\},\qquad DD=\{ab:a,b\in D\}.
~~~

Use natural logarithms and write

~~~math
 \begin{aligned}
  S(w)&=\ln|A|,& s(w)&=S(w)/w,& u(w)&=\ln(|3A|/|A|),
  \\ M(w)&=\ln|D|,& J(w)&=\ln(|DD|/|D|),&
  B_j&=\sum_{2^j\le w<2^{j+1}}\frac{[J(w)-2u(w)]_+}{w S(w)} .
 \end{aligned}
~~~

Here $3A=A+A+A$ and $0\le J\le M$, including when $`D=\{0\}`$. Set $s_j=s(2^j)$, $T_j=\ln(1/s_j)$ and $a_j=\ln(s_j/s_{j+1})$. By the [ordinary lift](a-single-power-and-a-tauberian-bound-for-the-minimum-ordinary-support.md#lifting-the-counts-and-comparing-widths) the $a_j$ are nonnegative, and $\lim s_j>0$ is equivalent to a uniform exponential lower bound for binary subset sums in the prime problem.

**Theorem 1.** For sufficiently large fixed $j_0$ we have $\sum_{j\ge j_0} B_j<\infty$ if and only if $\lim s_j>0$. If $s_j\to0$, then

~~~math
 \boxed{\displaystyle
 \sum_{j=j_0}^N B_j=T_{N+1}
        +O\left(1+\sqrt{T_{N+1}\ln(2+T_{N+1})}\right),\qquad
 \lim_{z\uparrow1}
     \frac{\sum_{j\ge j_0} B_j z^j}{\sum_{j\ge j_0} a_j z^j}=1 .}     \tag{1}
~~~

In particular a sufficient condition for **positive** uniform growth is the following power saving on products for some $\epsilon>0$, at all sufficiently large widths,

~~~math
             |DD|\le |D|^{2-\epsilon}\exp(\nu_w S(w)),
                \qquad \nu_w\ge0,\qquad
                       \sum_w \frac{\nu_w}{w}<\infty .                \tag{2}
~~~

There is also a test on subsets of $`D^*`$ below. A power saving here is measured on the scale of the decrease, which can be much smaller than the log size of the original word.

## The local estimate

Write $T=\ln(1/s(w))$, $E=\ln(2+T)/(1+T)$ and $P(b,c)=(s(b)-s(c))/(1/b-1/c)$ for $b<c$. For fixed $r\ge2$ let $`\mathcal C_r(D^*)`$ count ordered nonzero tuples $(v,a_1,\ldots,a_r)$ with $`v\prod_{i\in I} a_i\in D^*`$ for every subset $I$ of the directions. For $r=2$ this counts product collisions.

**Theorem 2.** For $T$ sufficiently large depending on $r$, $0<\theta\le1/2$, $\theta/E$ sufficiently large and $(1+\theta)w\le t\le2w$,

~~~math
 \boxed{\displaystyle
   \ln\max(1,\mathcal C_r(D^*))
          \le (2+O_r(E/\theta))P(w,t)+O_r(\ln(2+w)).}                \tag{3}
~~~

We give the proof, since using an ordinary binary word as the ambient set in the [cube bound](products-of-two-ordinary-binary-sums-at-every-prime.md#the-quantitative-estimates) would give the wrong leading term.

### Lifting the squares

Use the [minimizing lift and discrepancy construction](a-single-common-signed-value-at-every-start-of-one-word.md#intercepts-at-one-multiplier) with $\alpha$ reducing to $x$. We have $[\mathbb Q(\alpha):\mathbb Q]\le w$ and $M(\alpha)\le\sqrt w$ for Mahler measure. All the signed words in the definition of $D$ have width at most $2w$. Their equalities lift, giving a bijection with the corresponding intersection at $\alpha$. In addition the equality of two products lifts. Indeed the difference polynomial has degree below $4w$ and coefficient sum in absolute value at most $2w^2$. A nonzero evaluation has absolute norm at most

~~~math
                      (2w^2)^w(\sqrt w)^{4w}\lt p.
~~~

A zero reduction would force divisibility by $p$. Thus the entire cube count is unchanged. On nonzero vertices all square face identities are sufficient, since the ratio across an edge in a given direction is then independent of the other coordinates. In what follows $D$ denotes the lifted set in $K=\mathbb Q(\alpha)$.

### One metric on the two extreme windows

Use the [quotient estimates (6)–(7)](a-single-common-signed-value-at-every-start-of-one-word.md#a-quotient-for-recording-the-discrepancies) and the [chain of starts](a-single-common-signed-value-at-every-start-of-one-word.md#upper-bound-by-slicing-two-convex-bodies) at $`v=w+\lceil C_* E w\rceil`$ with the same sufficiently large absolute constant. They give a monic polynomial $G$ vanishing at $\alpha$ with unit constant term, $d=\deg G$, $H=\ln M(G)$ and $Y=L_v-vH$ for the binary log support $L_v$ at $\alpha$. The bounds we use are

~~~math
 \begin{aligned}
   1\le d&\ll Y/T,\qquad 0\le H\le L_v/v\le 2s(w),
   \\ M(w)&\le(1+O(E))Y,\qquad Y\le(1+O(E/\theta))P(w,t),
   \\ \ln\mathop{\mathrm{vol}}\mathcal Z_j(G)
                  &\le (j-d)H+Y+O(EY)\qquad(w\le j\le2w).
 \end{aligned}                                                        \tag{4}
~~~

Here $\mathcal Z_j(G)$ is the image of the centered unit cube in the integral power basis of $R=\mathbb Z[X]/(G)$. Put $k=w-d$ and let $U$ multiply by $X$ on $R$.

Partition $D$ into at most $\exp(O(EY))$ classes by the list of successive discrepancies modulo $G$ along the chain of starts from $0$ to $k$. Subtracting any fixed element in a class from all elements in it gives distinct evaluations of remainders $b\in R$ such that **both** $b$ and $U^{-k}b$ have width-$`w`$ representatives with coefficients bounded in magnitude by two. This follows by cancellation of the discrepancies at each consecutive pair of starts.

Use the [Lewis norms](all-ideals-at-a-single-slow-binary-word.md#two-lattice-costs-in-one-metric) for the first $j$ powers modulo $G$, and define

~~~math
     |b|_j^2=\|b\|_j^2+\|U^{-k}b\|_j^2,\qquad
     \mathcal F_j(A')=\max_{N\subseteq A'}(-\ln\det_j N).
~~~

The determinants are covolumes in the new norm and its orthogonal sums, with the zero lattice allowed. For the above class differences $|b|_j^2\le8d$ at $j\ge w$. The identity and $U$ contract from $j$ to $j+1$ in the new norms by commutation.

For each fixed $L\ge2$ and $w\le j\le w+Ld$ we have

~~~math
                    \mathcal F_j(R)\le Y+O_L(EY).                    \tag{5}
~~~

Indeed in the original Lewis norm minus log covolume of $R$ is at most $`\ln\mathop{\mathrm{vol}}\mathcal Z_j(G)`$. The new covolume is larger by the product of $\sqrt{1+\lambda_i^2}$ over the singular values of $U^{-k}$ in the old norm. This product is at least $e^{kH}$ by restricting to the real invariant subspace corresponding to roots inside the unit circle, where the absolute determinant is $e^{kH}$. This argument allows repeated roots. Now $w+Ld\le2w$ for sufficiently large $T$. By (4) the new minus log covolume is at most $Y+(j-w)H+O(EY)$. Finally the shared sites $k,\ldots,w-1$ give an integral basis with new lengths at most $\sqrt2$. Extend a basis of any sublattice to full rank using these vectors. The resulting determinant is at least that of $R$ and at most $2^{d/2}$ times that of the sublattice. This proves (5).

### The available height at one tuple of slopes

For $b_0=1,b_1,\ldots,b_{L-1}\in K^\times$ let $N$ be the number of $`z\in D^*`$ with $`b_i z\in D^*`$ for every $i$. We claim that for the degree-weighted projective height in the [common height theorem](common-losses-at-several-native-dilates.md#the-bound-for-ordinary-binary-sums),

~~~math
 \ln N>C_L EY\quad\Longrightarrow\quad
            \ln N+\mathcal H_K(\mathbf b)\le Y+O_L(EY).             \tag{6}
~~~

Let $\pi$ be evaluation at $\alpha$ on $R$. Put

~~~math
      I=\ker\pi,\qquad
      J'=\{(v_i)\in R^L:\pi v_i=b_i\pi v_0\text{ for every }i\}.
~~~

Keep a largest class for the simultaneous discrepancy lists of all $L$ coordinates and subtract one fixed tuple in that class. This gives at least $N\exp(-O_L(EY))$ points of $J'$ of squared norm at most $8Ld$, distinct modulo $I^{\oplus L}$. At each $j$ above, the [projection argument (6)](common-losses-at-several-native-dilates.md#a-projection-with-only-one-copy-of-the-width-cost) at threshold zero yields

~~~math
        \ln N\le\mathcal F_j(J')-L\mathcal F_j(I)+O_L(EY).          \tag{7}
~~~

Indeed the maximizing lattice in $I$ is primitive in $R$ because $I$ is primitive. Projecting off $L$ copies of that maximizer preserves distinctness. Adjoining those copies to lifts of a sublattice bounds the projected functional by the displayed difference. The Gaussian estimate at a sufficiently small fixed scale and threshold zero costs $O(Ld)$ including the norms of the points, absorbed in (7).

Take greatest-rank maximizers in $J'$. Both contractions carry them into the next maximizer, so at some $j$ in the range the rational span is stable under $U$. Otherwise the rank grows at every step, and rank $Ld$ already gives invariance. By (7) and the hypothesis in (6) this maximizer contains a point with $\pi v_0\ne0$, since the functional is additive on orthogonal products.

We may now use the [determinant and projective height argument](common-losses-at-several-native-dilates.md#the-determinant-and-the-projective-height) at threshold zero. Specifically, the generic image of this invariant span under $v_0+\sum_{i>0}Z_i v_i$ is a module. Its first component in the wedge calculation supplies the height polynomial for $\mathbf b$, including multiplicities. The remaining leading tensor has log norm at least $-\mathcal F_j(R)-(L-1)\mathcal F_j(I)$ by its two primitive basis wedges. The shear costs at most $d\ln(1+\sqrt{L-1})$ in any common metric on the copies. Hence

~~~math
 \mathcal F_j(J')+\mathcal H_K(\mathbf b)
           \le\mathcal F_j(R)+(L-1)\mathcal F_j(I)+O_L(d).
~~~

Combining with (5) and (7) at the very same width gives (6).

### Counting cubes

Take the $L=2^l$ subset products of $l$ directions in $K^\times$, with $1\le l<r$. Their projective height is the sum of the $l$ degree-weighted individual heights by taking the largest product at each place. The [packing bound (4)](products-of-two-ordinary-binary-sums-at-every-prime.md#how-many-slopes-have-a-given-height) therefore gives, for $q>C_L EY$,

~~~math
   \#\{(a_1,\ldots,a_l):\ln N\ge q\}
       \le\exp\big(2Y-2q+O_r(EY+\ln(2+w))\big).
~~~

Here $[K:\mathbb Q]\le d$ and $Y\le L_v\le2w$. Sum $N^2$ over the directions to count $(l+1)$-cubes, since any two nonzero starts determine the last direction. The part with $N\le\exp(C_L EY)$ is at most $`\exp(C_L EY)\mathcal C_l(D^*)`$. For the rest group $\ln N$ into intervals of length one and use the displayed bound, taking a right limit for the first interval. There are $O(1+w)$ intervals. Starting with $`\mathcal C_1(D^*)\le\exp(2M(w))`$ gives

~~~math
         \ln\max(1,\mathcal C_r(D^*))\le2Y+O_r(EY+\ln(2+w)).
~~~

This proves (3) by (4).

## Summation and the Abel limit

Let $`Z(w)=[M(w)-2u(w)]_+`$. The [single-word theorem (2)](a-single-common-signed-value-at-every-start-of-one-word.md#the-count-at-one-width) gives the assertions in (1) with $Z$ in place of $[J-2u]_+$. Since $J\le M$ this proves convergence when $\lim s_j>0$.

Suppose $s_j\to0$. Write

~~~math
 V_r(w)=\left[\ln\max(1,\mathcal C_r(D^*))-2M(w)\right]_+,
 \qquad \mathcal R_N=1+\sqrt{T_{N+1}\ln(2+T_{N+1})}.
~~~

We prove the bound

~~~math
       \sum_{2^{j_0}\le w<2^{N+1}}\frac{V_r(w)}{w S(w)}
                                             \ll_r\mathcal R_N .      \tag{8}
~~~

Use the [mesh and intercept estimates](a-single-common-signed-value-at-every-start-of-one-word.md#summing-the-single-word-counts). For clarity, in band $j$ take $r_j=\max(8,\lceil E(T_j)^{-1/2}\rceil)$ with $E(T)=\ln(2+T)/(1+T)$, rounding $2^j 2^{k/r_j}$ for $0\le k\le r_j$. List consecutive mesh points $g_i$ without repetitions. Set

~~~math
       p_i=P(g_i,g_{i+1}),\quad
       q_i=(1/g_i-1/g_{i+1})/s(g_i),\quad
       c_i=\ln(s(g_i)/s(g_{i+1})).
~~~

For late cells $g_i\le w<g_{i+1}$ in band $j$, the estimates there give

~~~math
 \begin{aligned}
       M(w)&\ge (1-O(1/r_j))p_{i-2},&
       P(w,g_{i+2})&\le (1+O(1/r_j))p_{i+2},
       \\ \sum_{g_i\le w\lt g_{i+1}}\frac1{wS(w)}
               &=(1+O(1/r_j))q_i,&
       q_i p_{i\pm2}&=(1+O(1/r_j))c_{i\pm2}.
 \end{aligned}
~~~

In particular the first estimate uses the lower bound for $M$ before subtracting $2u$. Use (3) with $t=g_{i+2}$ and $\theta$ a small multiple of $1/r_j$. We can omit the positive part in $V_r$ at a cost $O(1)$, since $`\mathcal C_r(D^*)\ge |D^*|^2`$ by using only one direction freely. The log error in (3) is summable after weighting, as $S(w)\gg 2^j j^{-3}$ in this band by the ordinary lift. Apart from that summable error the cell contributes at most

~~~math
              2(c_{i+2}-c_{i-2})
                 +O_r\big((c_{i+2}+c_{i-2})/r_j\big).
~~~

Summing the difference over consecutive cells leaves only bounded endpoint terms. Neighboring band mesh sizes are comparable, and the remaining error is bounded by a constant depending on $r$ times

~~~math
       1+\sum_{j=j_0}^N (T_{j+1}-T_j)/r_j
             \ll 1+\int_0^{T_{N+1}}\sqrt{E(t)}\,dt\ll\mathcal R_N .
~~~

This proves (8).

For $`D^*\ne\varnothing`$, Cauchy–Schwarz gives $`|DD|\ge |D^*|^4/\mathcal C_2(D^*)`$, so in every case

~~~math
    0\le Z(w)-[J(w)-2u(w)]_+\le M(w)-J(w)\le V_2(w)+4\ln 2 .
~~~

Using (8) gives the partial sums in (1). Those for $a_j$ are $T_{N+1}-T_{j_0}$. Both diverge, with ratio tending to one. Multiply their generating functions by $1-z$ to recover the series of coefficients. Any fixed initial segment contributes a bounded amount, proving the Abel limit in (1). The argument from partial sums to that limit is Abelian. The control of the partial sums themselves uses the two-sided intercept bounds.

## Positive growth from collisions on part of the mass

Under (2) we may take $0<\epsilon\le1$. Then $[J-2u]_+\le (1-\epsilon)Z+\nu_w S(w)$. If $s_j\to0$, (1) and the single-word theorem give a contradiction after summation, proving the stated sufficient condition.

There is a more flexible form. Fix $0<\delta\le1$, $r=\lceil4/\delta\rceil$ and $\epsilon_\delta=2^{-r-2}$. Mark a width if some $`C\subseteq D^*`$ has

~~~math
              |C|\ge |D|^\delta,\qquad
              \min\{|CC|,|C/C|\}\le |C|^{1+\epsilon_\delta}.
~~~

At each marked width the [cube lower bound (8)](products-of-two-ordinary-binary-sums-at-every-prime.md#forcing-growth-in-every-large-subset) gives $`\ln\mathcal C_r(D^*)\ge4 M(w)`$. Hence when $s_j\to0$,

~~~math
    \sum_{\substack{2^{j_0}\le w<2^{N+1}\\w\ {\rm marked}}}
                      \frac{Z(w)}{w S(w)}\ll_\delta \mathcal R_N .
~~~

The unrestricted sum is $T_{N+1}+O(\mathcal R_N)$. Thus to force positive growth it would suffice to find these subsets on widths carrying a fixed positive fraction of the divergent sum along any subsequence. The same conclusion holds for the radial sums by the Abel comparison. Neither the power saving (2) nor this positive-fraction property has been proved.
