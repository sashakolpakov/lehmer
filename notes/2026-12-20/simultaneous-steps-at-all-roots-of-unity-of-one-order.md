# Simultaneous steps at all roots of unity of one order

A sequence of units with log Mahler measure tending to zero would produce the following behavior. Take all rotations of one multiplier by the roots of unity of a suitable order. Use the **same** bits in every coordinate. Each small subfamily would allow both next steps almost everywhere in a width average. In the full family about half of the starting vertices would have no available step.

There is a stronger assertion about a single word. At each width take the vertex read from its initial bits. In the full family the availability of steps can be arranged to agree exactly with the newest bit at **every width**. In each small subfamily both steps are then available at almost all widths, with an explicit bound on the exceptional fraction. The exceptional widths can depend on the subfamily.

## The graphs

Fix a nontorsion algebraic unit $\beta$ with $K=\mathbb Q(\beta)=\mathbb Q(\beta^j)$ for every $j\ge1$. Write $H=\ln M(\beta)>0$. For an integer $t\ge1$ let $\Omega$ consist of one representative from each orbit of the $`t`$th roots of unity $\mu_t$ under the Galois group over $K$. Put

~~~math
   d_\zeta=[K(\zeta):K],\qquad
   h_J=H\sum_{\zeta\in J}d_\zeta,\qquad T=tH,\qquad J\subseteq\Omega .
~~~

For nonempty $J$ and a word $w=(b_0,\ldots,b_{n-1})$, with low positions first, set

~~~math
   a_J(w)=\left(\sum_{i=0}^{n-1} b_i(\beta\zeta)^i\right)_{\zeta\in J},
   \quad S_n(J)=\{a_J(w):w\in\{0,1\}^n\},\quad s_n(J)=|S_n(J)|.
~~~

At $a\in S_n(J)$ test the two steps $a\mapsto ((\beta\zeta)a_\zeta+b)_{\zeta\in J}$ with $b=0,1$. An available step ends in $S_n(J)$. Write $D_i(J,n)$ for the proportion of **distinct vertices** with exactly $i$ available steps.

Using all $t$ roots gives exactly the full graph for $\Omega$. Indeed conjugation over $K$ preserves every reading equality, including those testing the next steps. Moreover $\mathbb Q(\beta\zeta)=K(\zeta)$ since $(\beta\zeta)^t=\beta^t$ generates $K$. Thus $\ln M(\beta\zeta)=d_\zeta H$ by absolute heights, and different representatives give different minimal polynomials since any conjugation between two such multipliers must fix $\beta^t$. We have

~~~math
        h_\Omega=T,\qquad h_J\le |J|\varphi(t)H .
~~~

## Quantitative transition for distinct vertices

Write $\rho_J=\lim_{n\to\infty}n^{-1}\ln s_n(J)$, $\rho=\rho_\Omega$ and $\epsilon=\ln2-\rho$. These limits exist by subadditivity and equal the corresponding infima. Then

~~~math
 \begin{aligned}
       &\rho_J\le h_J,\qquad \rho_J=h_J
                       \quad\text{if } h_J\le\ln(49/48),
       \\ &0\le\epsilon\le\ln2-I(T)\ll (1+T)e^{-2T},
       \\ &I(T)=\tfrac12\big((1+z)\ln(1+z)+(1-z)\ln(1-z)\big),
                        \qquad z=\sqrt{1-e^{-2T}} .
 \end{aligned}                                                        \tag{1}
~~~

For the step counts we have

~~~math
 \boxed{\begin{aligned}
  \limsup_{N\to\infty}\frac1N\sum_{n=1}^N(1-D_2(J,n))&\le \rho_J,
  \\ \limsup_{N\to\infty}\frac1N\sum_{n=1}^N
         \left(D_1(\Omega,n)+2(D_2(\Omega,n)-1/2)\right)&\le 2\epsilon .
 \end{aligned}}                                                       \tag{2}
~~~

Always $D_2\ge1/2$, so the second line bounds the mean of $1/2-D_0$ as well. For a single representative with $d_\zeta H<(\ln2)/68$, the [pointwise scalar estimate (5)](the-last-binary-step-that-can-return.md#a-criterion-using-just-the-vertices-of-outdegree-zero) gives $D_0\to1-e^{-d_\zeta H}$ and $D_1\to0$. One may apply it at the scalar reductions below, since the fixed unit has bounded doubling there as shown in the same proof.

For the upper bound in (1) take the product of the [norm packing bounds](a-harmonic-sum-over-multipliers-in-one-rate-interval.md#the-interval-traversed-by-one-polynomial) at the different representatives. In particular

~~~math
                  \ln s_n(J)\le n h_J+O_{\beta,t}(\ln(2n)).
~~~

For the equality at small $h_J$, take all expanding roots of the product of the different minimal polynomials. On their real embedding space, using a plane per complex pair, let $U$ act by their reciprocals. The determinant in absolute value is $e^{-h_J}$, and the vector $\mathbf1$ is cyclic by Vandermonde since all roots are distinct. Thus the [triangular rounding theorem (2)](a-larger-determinant-range-for-triangular-rounding.md) gives positive volume to the set of infinite binary sums of $U^i\mathbf1$, by translating and scaling the corresponding signs. Cutting at $n$ covers it by $s_n(J)$ translates of its image under $U^n$. Indeed equality of readings implies equality at every conjugate and the prefixes use the reversed word. Volume comparison gives $s_n(J)\ge e^{nh_J}$.

For the full graph write $n=tl+a$, $0\le a<t$, and let $u_l$ be the number of ordinary sums at $\beta^t$ of width $l$, with $u_0=1$. Fourier inversion over $\mu_t$ recovers the readings on the $t$ residue classes of positions separately, up to nonzero factors $\beta^j$. Hence

~~~math
                s_n(\Omega)=u_{l+1}^a u_l^{t-a}.                       \tag{3}
~~~

The log measure of $\beta^t$ is $T$ by the field assumption. The [finite peak estimate](../../research/lehmer-mahler-measure/the-sharp-lehmer-bound-and-signed-polynomial-gcds.md#a-bound-on-the-largest-binary-word-fiber) gives $u_l\ge e^{l I(T)}$. This proves the bound on $\epsilon$ since $\ln2-I(T)$ is the binary entropy at $(1-z)/2\asymp e^{-2T}$.

In the same coordinates a step rotates the readings one place to the right, multiplying the last by $\beta^t$ and adding the bit when moving it to the first position. For $a=0$ the degree proportions are exactly those at $\beta^t$ and width $l$. If $a>0$, the first position always accepts both bits. Only the move from residue $a-1$ to $a$ can fail, giving

~~~math
            D_1(\Omega,n)=0,\qquad D_2(\Omega,n)=u_l/u_{l+1}
                                              \quad(0\lt a\lt t).
~~~

To prove (2), abbreviate $s_n=s_n(J)$. Every member of $S_{n-1}(J)$ has both steps, so $D_2\ge s_{n-1}/s_n\ge1/2$ and $1-D_2\le\ln(s_n/s_{n-1})$. Also the $2s_n$ outgoing steps before restriction cover $S_{n+1}(J)$. At least $s_{n+1}-s_n$ steps leave the set. Therefore

~~~math
         D_1+2(D_2-1/2)\le 2-s_{n+1}/s_n
                                    \le 2\ln(2s_n/s_{n+1}).
~~~

Sum and telescope, taking $J=\Omega$ in the last inequality.

## The same word in the different graphs

There is a single infinite word $b_0,b_1,\ldots$ with the following properties. Take the vertex read from the first $n$ bits, and write $e_J(L)$ for the number of widths $1\le n\le L$ at which at least one of its two steps in the $J$ graph is unavailable. Put $p_L=L^{-1}\sum_{i<L}b_i$ and let $\mathcal H(p)=-p\ln p-(1-p)\ln(1-p)$ with $0\ln0=0$.

* At **every** width in the full graph the vertex has both steps if $b_{n-1}=0$ and neither step if $b_{n-1}=1$.
* For every $L\ge1$ and simultaneously every nonempty $J\subseteq\Omega$,

~~~math
 \boxed{\begin{aligned}
        e_J(L)\ln2&\le\ln s_L(J)+\epsilon L+3\ln(L+1)+A,
        \\ L(\ln2-\mathcal H(p_L))&\le\epsilon L+3\ln(L+1)+A,
 \end{aligned}}                                                       \tag{4}
~~~

where $A=\ln(16(2^{|\Omega|}+1)/(1-e^{-\rho}))$. In particular

~~~math
       \limsup_{L\to\infty}\frac{e_J(L)}{L}
                        \le\frac{\rho_J+\epsilon}{\ln2},\qquad
       \limsup_{L\to\infty}|p_L-1/2|\le\sqrt{\epsilon/2}.               \tag{5}
~~~

The last inequality follows from $\ln2-\mathcal H(p)\ge2(p-1/2)^2$ by the second derivative. The distinction between (2) and (4) matters because a uniform vertex need not project to a uniform vertex.

### Saving a bit at every failed step

Call a finite word of length $L$ bad if either estimate of (4) fails for that word, using its own initial segments. Let $B_L$ count these words. For a fixed $J$, encode a word by its reading at width $L$ and decode from the highest bit down. At a stage with $n$ bits left, their reading is known by subtracting the higher terms. If either next step fails for this reading at width $n$, its highest bit must be one, since a zero puts it in $S_{n-1}(J)$. In that case no bit is sent. At each other stage send the actual bit. Given the initial reading this code is prefix-free, because the decoder recognizes completion at zero remaining positions. Its length is exactly $L-e_J(L)$ bits. Consequently the number violating the first estimate for $J$ is at most

~~~math
       s_L(J) 2^L \exp(-\ln s_L(J)-\epsilon L-3\ln(L+1)-A)
                   =e^{\rho L-A}(L+1)^{-3}.
~~~

For the second estimate use $\binom Li\le e^{L\mathcal H(i/L)}$ at each of the $L+1$ possible counts. Summing these estimates gives

~~~math
           Q=\sum_{L\ge1}B_L e^{-\rho L}
             \le (2^{|\Omega|}+1)e^{-A}
                        \sum_{L\ge1}(L+1)^{-2}
             \le (1-e^{-\rho})/16 .                                   \tag{6}
~~~

### Forcing the full graph to reject both choices

For each length $N$ take the lexicographically least word of each full reading, comparing from the highest position down with zero preferred. There are $s_N(\Omega)\ge e^{\rho N}$ such representatives. Every contiguous subword is least for its reading, since replacing it by a smaller word with the same reading would decrease the entire representative.

Mark a position $1\le j<N$ if some subword starting there, of length $n\le N-j$, has highest bit one and at least one available step in the full graph at width $n$. Whether $j$ is marked is determined by positions $j,\ldots,N-1$. For any such available step with digit $b$ one must have $b_{j-1}\ne b$. Otherwise the actual subword extended by one lower digit has a reading attainable with just $n$ digits, giving a smaller representative by setting the highest bit to zero. In particular a mark determines the bit immediately below it.

Fix $M\ge1$. We need a representative having an unmarked $j$ in $1\le j\le N-M$ such that no prefix of the suffix starting at $j$ is bad. Suppose a representative has no such position. Scan from position one upwards until passing $N-M$. At a mark advance one position. At an unmarked position take one bad block starting there and advance past it. This partitions positions from one up to the stopping point into disjoint bad blocks separated by gaps consisting of marks. Initial and final gaps can be empty. There remain fewer than $M$ untouched high bits, and position zero is free.

For a fixed partition, count possibilities from high to low. A gap of length $g$ has at most two fillings given all bits above it. After choosing its highest bit, the marks determine the others. A bad block of length $L$ has at most $B_L$ fillings. Normalize by $e^{\rho N}$ and sum over all lengths and all $N>M$. Each gap costs at most

~~~math
                      P=\sum_{g\ge0}2e^{-\rho g}
                            =2/(1-e^{-\rho}),
~~~

each bad block costs $Q$, and the free ends cost a constant depending on $M$. Thus the total normalized count of representatives without the desired position is bounded by a constant times $\sum_{r\ge0}P^{r+1}Q^r<\infty$ by (6). The normalized count of all representatives is at least one at every $N$. This proves existence of the desired position for arbitrarily large $N$.

Take the suffix at that position. It has length at least $M$, every prefix satisfies (4), and the unmarked condition gives the full graph assertion at each prefix ending in one. Prefixes ending in zero always admit both steps. Let $M\to\infty$ and pass to a subsequence stabilizing on each finite initial segment. This yields the claimed infinite word.

The proof also allows any countable list of additional finite tuples of multipliers as tests in (4), for instance powers and reciprocals. For each such tuple use its own reading count and graph. Give the tests, including the original ones and the bit-frequency test, positive weights $w_j$ of sum at most one and replace $A$ by $\ln(16/((1-e^{-\rho})w_j))$ in test $j$. The union bound (6) still holds. In particular (5) holds simultaneously for all finite tuples of algebraic units, with $\rho_J$ defined by the tuple's binary support count and bounded by the sum of its log measures. The marked positions continue to use only the original full graph.

## Consequence if the infimum vanishes

If the positive log measures of algebraic units have infimum zero, choose $\beta$ as above with $H\to0$ using the [primitive representative in the stable field](one-prime-divisor-samples-all-the-slow-multiplicative-classes.md#one-field-for-every-candidate-on-a-line). To choose $t$ explicitly let $u$ be the largest factorial at most $H^{-1/2}$ and $\omega=u/\varphi(u)$. Then $\omega\to\infty$ since for $u=m!$ the Euler product defining $\omega$ dominates $\sum_{j\le m}1/j$. Take

~~~math
          t=u\left\lceil\frac{\sqrt\omega}{uH}\right\rceil,
          \qquad k=\lfloor\omega^{1/4}\rfloor .
~~~

Now $\sqrt\omega\le T\le\sqrt\omega+\sqrt H$, $\varphi(t)H\le T/\omega$, and $k\to\infty$. First take width limits for each fixed choice of $\beta,t$, then send $H$ to zero. The bounds in (2) and (5) for each group of at most $k$ coordinates are uniformly $o(1)$ for the fraction missing at least one step. The full graph has $D_0$ tending to $1/2$ in width mean and $D_1$ tending to zero in width mean. On the single word the fraction with neither step approaches $1/2$ in the same iterated limit. In particular, a prohibition of this behavior for any fixed upper bound on the sizes of the tested subfamilies would suffice for a positive gap, provided the prohibition is uniform as the order of rotation grows.

## Realizing the graphs at one prime

Fix $\beta,t$ with $\varphi(t)H<\ln2$. For each sufficiently large $N$ one may work at a single $N$-bit prime splitting completely in the normal closure of $K(\mu_t)$. Such primes exist by the [degree-one prime ideal estimate](prime-ideal-counts-at-exponential-degrees.md) for this fixed Galois field. At any such prime choose a place and let $x$ be the image of $\beta$. Then the rotations are all $x\xi$ with $\xi^t=1$ in $\mathbb F_p$. For every $\zeta$ a nonzero difference of two readings through width $N+1$ has absolute norm in $\mathbb Q(\beta\zeta)$ at most

~~~math
                  (N+1)^{[K(\zeta):\mathbb Q]}
                                      e^{(N+1)d_\zeta H}\lt p
~~~

for large $N$. Thus the prime preserves all equality and step tests at all widths through $N$, individually and jointly, including those on the chosen word. The same bound for $(\beta\zeta)^i-1$ gives order greater than $N$ at every rotation. The transfer here concerns the original finite family of twists. The graph sizes can be very different, and the argument supplies no uniform lower bound on the scalar exit proportion.
