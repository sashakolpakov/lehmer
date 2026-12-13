# The binary growth rate after retaining a positive fraction of power blocks

For a fixed nontorsion algebraic unit $\alpha$ and a finite set of nonnegative integer sites $I$, put

```math
 f(I)=\ln\left|\left\{\sum_{i\in I}\epsilon_i\alpha^i:\epsilon_i\in\{0,1\}\right\}\right| .
```

Let $J_{L,z}$ retain the sites in $[0,L)$ independently with fixed probability $z\in[0,1]$. The rate $s_\alpha(z)=\lim_{L\to\infty}L^{-1}\mathbb E f(J_{L,z})$ exists by subadditivity of the expectations. It equals the limit in probability of the normalized logarithmic support conditional on the retained mask. Changing one site changes $f$ by at most $\ln2$, so bounded differences give exponential concentration at fixed positive accuracy.

Suppose $M(\alpha)<2$, set $n=\lceil\log_2p\rceil$ and prescribe any integer number of slots $F=F(n)\to\infty$, $F\le n$. Give each slot length $h=\lfloor n/F\rfloor$ and let $N=Fh$. On a positive-relative-density set of primes there are marks $x$ of order greater than $\sqrt p/(\ln p)^2$ with full binary exponent $\ln|S_n(x)|=ns_\alpha(1)+o(n)$. Retaining a uniformly sampled set of $k$ of the $F$ slots with $k/F\to z$ gives the ordinary finite-field support at the retained positions with

```math
                  N^{-1}\ln|S_{\mathrm{retained}}(x)|
                            \longrightarrow s_\alpha(z)                  \tag{1}
```

in probability at each of the constructed marks. The normalization uses the number $N$ of tiled sites. The result holds simultaneously in the sense that the primes and marks are selected before any slot mask is chosen. In fact the whole finite-field equality partition on the $n$ ordinary sites is exactly the native partition at the radical described below, including every fiber on every deterministic mask.

At small retention density there is an asymptotic expansion to every fixed order. If the least weight of a nonzero signed polynomial relation at $\alpha$ is $w$ and $\mathcal R$ is the finite collection of its weight-$`w`$ supports up to shifts, then

```math
            s_\alpha(z)=z\ln2-|\mathcal R|\ln\!\left(\frac{2^w}{2^w-1}\right) z^w
                                  +O_\alpha(z^{w+1}) .                  \tag{2}
```

In particular, for Lehmer's degree-ten Salem number the first loss is $6\ln(32/31)z^5$. The same six normalized configurations give the first-collision scale for a vanishing fraction of retained slots; (1) and (2) describe the conditional support size when a fixed positive fraction is used. [Six patterns and the first random collision](the-sharp-random-block-threshold-for-an-ordinary-binary-collision.md)

## Preserving all binary comparisons at the prime reductions

Use the prime-index radical $\beta^q=\alpha$, with $q=o(n)$, $n/q\to\infty$, $[\mathbb Q(\beta):\mathbb Q(\alpha)]=q$, and scalar reduction $x$ of $\beta$. The construction permits $n/q=F^{o(1)}$ by slowing its free parameter. It supplies the stated prime density and high order. [Choice of the radicals and their full binary rate](when-a-shrinking-annulus-contains-only-the-constant-character-at-a-slow-power-list.md#choosing-all-the-radicals-on-the-same-primes)

For a signed word of length $l$ at $\alpha$, its value at each conjugate $\lambda$ has modulus at most $l\max(1,|\lambda|^{l-1})$. The number of different values is at most $(1+2l)^d M(\alpha)^{l-1}$, where $d=[\mathbb Q(\alpha):\mathbb Q]$. To see this, scale each embedding by $\max(1,|\lambda|^{l-1})^{-1}$. The scaled integer values lie in a real $d$-dimensional ball of radius $l$ in the coordinate maximum norm, treating complex embeddings in conjugate pairs. Their mutual separation is at least $M(\alpha)^{-(l-1)/d}$ by the nonzero integer norm of a difference. Volume packing proves the bound. Splitting the $n$ radical sites into residue classes modulo $q$ therefore bounds the number of distinct native signed values by

```math
                    \exp\big(n\ln M(\alpha)+O_\alpha(q\ln(2+n/q))\big) .
```

Choose one signed representative for each **nonzero** native value. The logarithm of its absolute integer norm in $\mathbb Q(\beta)$ is at most $dq\ln n+n\ln M(\alpha)$. On the dyad $X=2^{n-1}<p<2X$, summing the dyadic prime divisors of these norms over all representatives and the at most $n$ candidate indices $q$ costs $X^{\log_2 M(\alpha)+o(1)}$ primes. This preserves the positive density since $M(\alpha)<2$. At each surviving reduction, all native signed values retain their vanishing status, because equal native values reduce identically. This proves exact transfer for every ordinary binary comparison, regardless of the selected sites. The same argument works simultaneously for signed digit caps $D$ satisfying $q\ln(2+D)=o(n)$ by using $Dl$ in the packing and norm bounds and sieving at the largest chosen cap.

For any mask, native radical power-basis independence expresses its log support as the sum of $f$ on the masks in the $q$ residue classes, subtracting the initial residue and dividing each exponent by $q$. Each class contains $l=\lfloor N/q\rfloor$ or $\lceil N/q\rceil$ sites, and $l\to\infty$ since $N\ge n/2$. No two sites in the same class are in the same slot, as $h<q$. Under independent retention of the slots with probability $z$, the sites in each one class thus have precisely the Bernoulli law, even though different classes can be dependent. Sum their expectations to get $N^{-1}\mathbb E\ln|S_{\mathrm{retained}}(x)|\to s_\alpha(z)$. With $z_n=k/F\to z$ the same follows by coupling Bernoulli masks at the two probabilities: the normalized expectation changes by at most $(\ln2)|z_n-z|$.

Changing one slot changes the log support by at most $h\ln2$. Independent sampling gives a tail bound $2\exp(-c\epsilon^2 F)$ for a deviation by $\epsilon N$ from its expectation. To transfer to fixed-size sampling, randomly permute the slots and couple the first $k$ slots with the first $K$ slots where $K$ is independent binomial with parameters $F,k/F$. The latter mask has independent retention and the difference in log supports is at most $|K-k|h\ln2$. The binomial tail and bounded differences thus give (1), with probability of fixed-$`\epsilon`$ deviations from the limiting rate at most $O(\exp(-c\epsilon^2 F))$ once the expectation is sufficiently close to the limit.

## Uniform boundary cost for any mask

For adjacent intervals of lengths $a,b$ and arbitrary masks in these intervals, splitting the word costs at most

```math
  0\le f(I)+f(J)-f(I\cup J)\le C_\alpha\ln(2+\min(a,b)).                \tag{3}
```

By shift invariance take the first interval to start at zero. Let $A,B$ be independent choices of *endpoints* of the two masks, with $B$ read from exponent zero. Fix one decomposition $A_0+\alpha^a B_0$ of a total endpoint. Every other decomposition gives an algebraic integer $D=B-B_0=(A_0-A)/\alpha^a$. At each contracting conjugate of $\alpha$ its size is bounded by a fixed geometric series using the $B$-difference; at each expanding conjugate use the divided $A$-difference and a fixed geometric series in negative powers. At a unit-circle conjugate it is bounded by $\min(a,b)$. These constraints admit at most $O_\alpha((2+\min(a,b))^d)$ integer values, by integer-lattice packing in the fixed field. Each determines at most one additional decomposition. Counting all pairs gives (3). Repeatedly appending blocks of length $L$ and taking the limit shows

```math
    0\le L^{-1}\mathbb E f(J_{L,z})-s_\alpha(z)
                                     \le C_\alpha\ln(2+L)/L .             \tag{4}
```

This uniform error holds for every retention probability, also with neutral conjugates present.

## Differentiating the growth rate at positive density

On every compact interval $[\epsilon,1-\epsilon]\subset(0,1)$ the function $s_\alpha$ is continuously differentiable and

```math
       |s'_\alpha(z')-s'_\alpha(z)|\ll_{\alpha,\epsilon}
                   |z'-z|\ln^2(2/|z'-z|) .                              
```

Put $A_L(z)=\mathbb E f(J_{L,z})$ and $D_L(z)=2A_L(z)-A_{2L}(z)$. By (3), $D_L$ is the Bernoulli expectation of a nonnegative function of $2L$ bits bounded by $C_\alpha\ln(2+L)$. For a mask with $v$ retained bits its probability has logarithmic derivative $B=(v-2Lz)/(z(1-z))$. Thus $\mathbb E B^2=2L/(z(1-z))$ and $|\partial_z B|\ll_\epsilon L$ at fixed $v$. Differentiating the finite expectation once and twice gives

```math
              |D'_L(z)|\ll_{\alpha,\epsilon}\sqrt L\ln(2+L),\qquad
              |D''_L(z)|\ll_{\alpha,\epsilon} L\ln(2+L).
```

In fact the second derivative uses the density multiplier $B^2+\partial_z B$. The series $s_\alpha=A_1-\sum_{j\ge0}D_{2^j}/(2\cdot 2^j)$ telescopes, by (4). Its first derivative converges uniformly by the first estimate. To bound the variation of that derivative over a distance $t$, use the second estimate on $2^j\le t^{-2}$, summing $O(t\ln(2+2^j))$ per level, and the first estimate in the tail. The claimed modulus follows. Starting the telescoping at any $L$ also gives

```math
            |s'_\alpha(z)-A'_L(z)/L|\ll_{\alpha,\epsilon}
                              \ln(2+L)/\sqrt L .                         
```

The derivative measures an actual change in masked support. For a uniform site $j<L$, sample the other $L-1$ sites independently and let $B$ be their endpoint set in characteristic zero. Differentiating each Bernoulli coordinate in turn gives

```math
 \frac{A'_L(z)}{L}=
          \mathbb E\ln\left(2-\frac{|B\cap(B+\alpha^j)|}{|B|}\right).
```

On the prime reductions, sample every slot except a uniformly chosen one with probability $z$. The mean log ratio obtained by adding that withheld slot, divided by $h$, tends to $s'_\alpha(z)$. Indeed it equals $N^{-1}$ times the derivative of the expected masked log support. The latter expectation is the sum of the $A_l(z)$ over the residue classes by exact partition transfer. Apply the uniform derivative estimate at both neighboring class lengths. In particular $0\le s'_\alpha(z)\le\ln2$.

For all $z$ one also has $zs_\alpha(1)\le s_\alpha(z)\le\min(z\ln2,s_\alpha(1))$. For the lower bound choose one lexicographically least full word per native endpoint and sample these representatives uniformly. On any mask, two distinct projected patterns from these representatives cannot have equal endpoint: substituting the earlier pattern for the later one on the same sites would contradict lexicographic minimality of a representative. Their projected entropy is at most the log support on that mask. The entropy chain rule and conditioning show that a Bernoulli mask retains expected projected entropy at least $z$ times the original full entropy. Dividing by length gives the lower bound. The two upper bounds follow from the number of bits and monotonicity.

## Coefficients from finite sets of positions

For nonempty finite $I$ define the mixed difference

```math
        a(I)=\sum_{J\subseteq I}(-1)^{|I|-|J|} f(J),\qquad
        c_t=\sum_{\substack{|I|=t\\ \min I=0}}a(I) .
```

Each $c_t$ is a finite sum after zero terms are discarded. Indeed choose $G(t)=\lceil1+d\ln(2t)/\ln M(\alpha)\rceil$. A zero signed relation on at most $t$ sites separated into left and right parts by a gap $g>G(t)$ must vanish separately on the two parts. Otherwise its upper part divided by the first upper power has nonzero integer norm, bounded in modulus by $t^d M(\alpha)^{-g}<1$ exactly as in the native gap estimate. If one part is empty, separate vanishing is automatic. Thus the endpoint set on every subset of $I$ is the Cartesian product of its two side readings whenever such a gap lies between successive positions of $I$. Its logarithm is additive, which gives $a(I)=0$ by the alternating sum across the gap. The remaining patterns have span at most $(t-1)G(t)$. [Norm proof of the gap bound](the-sharp-random-block-threshold-for-an-ordinary-binary-collision.md#a-finite-collection-of-signed-patterns-at-the-base-unit)

For every fixed $W\ge1$ one has

```math
                         s_\alpha(z)=\sum_{t=1}^W c_t z^t
                                                +O_{\alpha,W}(z^{W+1}) . \tag{5}
```

Here are the error estimates. Take $L=\lceil z^{-(W+2)}\rceil$, $G=G(L)=O_{\alpha,W}(\ln(2/z))$, and split the Bernoulli mask into clusters separated by successive retained-site gaps exceeding $G$. By the preceding norm argument, $f$ is exactly additive over these clusters, for the realized mask and every subset of it. The truncation $`\sum_{I\subseteq J_{L,z},\,1\le |I|\le W}a(I)`$ also splits, and agrees with $f$ on clusters of size at most $W$ by ordinary Möbius inversion. On a cluster of size $t>W$ the absolute difference is $O_W(t^W+t)$, since $|a(I)|\le 2^W W\ln2$ in the truncation.

The expected number of clusters of size exactly $t$ is at most $Lz^tG^{t-1}$: select a first site and the positive lengths, each at most $G$, of the $t-1$ successive gaps. Requiring the listed sites to be retained already costs $z^t$. Thus the expected truncation error divided by $L$ is $O_W(z^{W+1}G^W)$ when $zG\le1/2$. Each term in the truncated expectation has probability $z^{|I|}$. For a fixed size $t\le W$, the normalized sum of the coefficients over $[0,L)$ is $c_t+O_{\alpha,W}(1/L)$, because each of the finitely many nonzero normalized patterns of span $v$ has $L-v$ placements for sufficiently large $L$. Together with (4) this proves (5) first with error $O_{\alpha,W}(z^{W+1}\ln^W(2/z))$. Applying this intermediate estimate at degree $W+1$ and absorbing its last term gives (5) as stated. This is an asymptotic expansion; convergence of its infinite series for general units is a separate question.

For $t<w$ every $t$-site mask is injective, so $c_1=\ln2$ and $c_t=0$ for $1<t<w$. At minimum weight $w$, a support allowing a signed relation allows only one sign pattern up to a common sign. Two other signings would yield a nonzero signed relation on fewer sites by adding or subtracting and dividing by two. On that support exactly one pair of the $2^w$ binary choices collides, because any collision uses every site. Thus $a(I)=\ln(1-2^{-w})$ for the supports in $\mathcal R$ and zero for the other size-$`w`$ supports. This gives (2).

## A convergent expression without neutral conjugates

Suppose every conjugate of $\alpha$ is off the unit circle. Then one can use a fixed integer gap $G$ independent of the word size. At contractions, bound the divided upper part of a signed relation by $(1-|\lambda|)^{-1}$; at expansions the divided lower part is bounded by $|\lambda|^{-g}(1-|\lambda|^{-1})^{-1}$. The product gives $C_\alpha M(\alpha)^{-g}$ for the norm of a nonzero tail. Choose $G\ge1$ so this is less than one for $g>G$. Thus any run of successive retained sites with gaps at most $G$ has an independent support contribution from all other such runs.

For positive integers $b_1,\ldots,b_{t-1}\le G$ put $`I_b=\{0,b_1,b_1+b_2,\ldots,b_1+\cdots+b_{t-1}\}`$. The exact Bernoulli rate is

```math
   s_\alpha(z)=(1-z)^{2G}\sum_{t\ge1} z^t
         \sum_{1\le b_1,\ldots,b_{t-1}\le G}
                      (1-z)^{\sum_i(b_i-1)} f(I_b) ,\qquad 0\lt z<1 .
```

Indeed an occurrence with a specified first site needs $G$ preceding and $G$ following vacant sites, the $t$ occupied sites and all vacant sites of the internal gaps. Its rate is the corresponding displayed probability. A cluster has a geometric tail because the conditional probability that the next retained site is within distance $G$ equals $1-(1-z)^G<1$. This bounds boundary-cluster errors in a long finite word and gives the formula by linearity. Since $f(I_b)\le t\ln2$, the series converges uniformly also in a complex neighborhood of each real $z\in(0,1)$ by the strict bound $\sum_{b=1}^G z(1-z)^{b-1}<1$. Thus $s_\alpha$ is real analytic there.

Every positive erasure fraction strictly reduces the full exponent for such a unit. In (3) the joining cost is bounded by a constant $C_\alpha$, so $f([0,L))\le Ls_\alpha(1)+C_\alpha$ for every $L$. The full exponent is positive since one expanding conjugate makes powers on a fixed sufficiently long stride dissociated. Partition a word into length-$`L`$ blocks with $L>C_\alpha/s_\alpha(1)$. When $j$ whole blocks are empty, the remaining at most $j+1$ intervals have total length at most $N-jL$. Subadditivity bounds their log support by $(N-jL)s_\alpha(1)+(j+1)C_\alpha$. The expected number of vacant blocks divided by $N$ tends to $(1-z)^L/L$. Hence $s_\alpha(z)\le s_\alpha(1)-(s_\alpha(1)-C_\alpha/L)(1-z)^L<s_\alpha(1)$ whenever $z<1$.
