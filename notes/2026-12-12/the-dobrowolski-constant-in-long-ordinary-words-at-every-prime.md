# The Dobrowolski constant in long ordinary words at every prime

Put $n=\lceil\log_2p\rceil$, $Q=\ln p$, $a=\ln2$, $F(t)=(\ln t/\ln\ln t)^3$ for large $t$, and $f=F(n)$. Write $Y_m(x)$ for the number of binary subset sums of $1,x,\ldots,x^{m-1}$ in $\mathbb F_p$. Take the minimum or maximum over $x$ of order greater than $2n^2$. Define the extended real constant

```math
 \mathcal D=\liminf_{\deg\alpha\to\infty} F(\deg\alpha)\ln M(\alpha),
```

where $\alpha$ ranges over nontorsion algebraic units. Louboutin gives $\mathcal D\ge9/4$. For every fixed $0<A<\mathcal D$, at every sufficiently large prime, simultaneously at all eligible multipliers and all integer widths $n\le m\le nf$,

```math
 \ln Y_m(x)\ge (1-o(1))\min\left\{\frac{Am}{f},
                           \frac{2aQ}{\ln\ln f}\right\}.                 \tag{1}
```

Thus an individual ordinary word retains the full leading arithmetic coefficient through widths $m=o(nf/\ln\ln f)$. For any integer schedule $n\le m(n)=o(nf/\ln\ln f)$, the exact coefficient is

```math
 \liminf_{p\to\infty}\frac{f}{m(n)}\min_x\ln Y_{m(n)}(x)=\mathcal D.   \tag{2}
```

For a different statistic let $R(p)$ be the maximum over eligible $x$ of the least $r$ for which $\prod_{j=1}^rY_{jn}(x)\ge p$. Then

```math
             \limsup_{p\to\infty}\frac{R(p)}{\sqrt{F(n)}}
                       =\sqrt{\frac{2\ln2}{\mathcal D}}.               \tag{3}
```

Use zero on the right at $\mathcal D=+\infty$. Any improvement over the unconditional $\sqrt{8\ln2/9}$ coefficient in the three-halves power of $\ln n/\ln\ln n$ therefore improves the global asymptotic Dobrowolski constant. A little-oh improvement in that scale is equivalent to $\mathcal D=+\infty$. [All-prime triangular upper bound](a-triangular-product-of-ordinary-subset-counts-at-the-same-prime.md) · [Louboutin's constant](../../solved-conjectures/research/lehmer-mahler-measure/effective-degree-and-the-number-of-small-supports-for-growing-digit-alphabets.md#the-effective-degree-in-the-lower-bound)

## A long prefix at one prime

Use the stable filtration of the index-$`p`$ lattice $L_t$ of integer words of width $t$ vanishing at $x$, at a cutoff $w$ tending to infinity. Let $V_t$ span its part through slopes at most $w$. Write $k_t$ for its codimension. The projection $\Gamma_t$ of $L_t$ off $V_t$ has every positive-rank $j$ subdeterminant greater than $e^{wj}$, so $k_t\le Q/w$. Padding and shifting by one site carry $V_t$ into $V_{t+1}$, hence $k_t$ is nonincreasing whenever $V_t\ne0$. In the interval $m-\lfloor Q/w\rfloor-2\le t\le m$ all $V_t$ are nonzero for large $p$. Either $k_m=0$, or two consecutive positive ranks agree there. [Filtration, padding and equality of consecutive ranks](../../solved-conjectures/research/lehmer-mahler-measure/lifting-small-binary-supports-at-logarithmic-width-at-every-prime.md#following-the-congruence-lattice-as-the-word-grows)

At an equal pair starting at $t$, its low space consists of the polynomial multiples in a consecutive list of shifts of a primitive integral polynomial $P$, with $P(x)=0$ and $\deg P\le k_t$. For a fair independent binary difference word $U$ at width $t$, let $J_0$ be the probability that its orthogonal projection off $V_t$ is zero, and $J_x=\Pr[U(x)=0]$. The tilted projected atom bound and the weakly stable Gaussian sum give

```math
 J_x\le J_0\sum_{z\in\Gamma_t} e^{-\|z\|^2/2}
 \le J_0\big(1-e^{-e^{2w}/(4\pi e)}\big)^{-k_t}.                     \tag{4}
```

If only the zero signed word projects to zero, $J_0=2^{-t}$. Otherwise $P$ divides a nonzero signed word. A marked nonmonomial irreducible factor is consequently a monic unit polynomial, and it is nontorsion since its degree is below $n$ and the order exceeds $2n^2$. At a complex root of this factor put $H=\ln M$. Its native collision probability bounds $J_0$ from above, and is at most $\exp[-t I(H)]$, where $I$ increases and $I(H)/H\to1$ at zero. Uniformly over these factors $I(H)\ge A/f$ for all sufficiently large $p$ by choosing a constant strictly between $A$ and $\mathcal D$, eventual monotonicity of $F$, and the positive gap in bounded degree. Thus in either case

```math
 \ln Y_m(x)\ge-\ln J_x\ge tA/f-O\big((Q/w)e^{-c e^{2w}}\big).        \tag{5}
```

Here $t=m-O(Q/w)$, and $c>0$ is absolute. Formula (4) applies directly to the orthogonal projection of independent differences at this $t$ at any ratio $t/Q$. [Projected atom inequality and Gaussian sum](../../solved-conjectures/research/lehmer-mahler-measure/when-a-modular-binary-collision-is-already-an-algebraic-collision.md#bounding-each-projected-atom-relative-to-the-zero-atom)

If $k_m=0$, the dual of $e^{-w}L_m$ is weakly stable. There is a random representative uniform on the real torus modulo $L_m$ whose coordinates are centered subgaussians of parameter $O(e^w)$, with an absolute implied constant. Rounding coordinates gives a uniform integer residue. Divide each rounded coordinate into a centered remainder of magnitude at most $B$ and an integer carry in radix $2B+1$. For $u=B e^{-w}\ge1$, each carry has entropy at most $C(1+u^2)e^{-c u^2}$ by the coordinate tail bound. The bounded-digit endpoint together with all carries determines the uniform residue. Take $B=\lceil C_1e^w\sqrt{\ln f}\rceil$ with $C_1$ a sufficiently large absolute constant. The total carry entropy is $o(Q)$ since $m\le nf$. Translating to digits $0,\ldots,2B$ and expanding each one in binary bounds the bounded-digit support by $Y_m^{\lceil\log_2(2B+1)\rceil}$. Hence

```math
          \ln Y_m(x)\ge\frac{(1-o(1))aQ}{w+\tfrac12\ln\ln f+O(1)}.    \tag{6}
```

The parameter dependence in (6) follows by scaling the dual lattice before applying the subgaussian theorem. [Uniform representatives and carry entropy](../../solved-conjectures/research/lehmer-mahler-measure/bounded-digits-and-character-projections-at-logarithmic-width.md#how-many-residues-a-fixed-alphabet-covers)

Write $l=\ln\ln f$. If $m/f\le Q/l^2$, use $w=l$. Then $e^{2w}=(\ln f)^2$, the error in (5) is $o(n/f)$, and (6) exceeds the first entry of (1). Otherwise use $w=\sqrt l$. The error in (5) is $o(Q/l^2)$ since $e^{2\sqrt l}\gg\ln l$. In this range (6) is the second entry of (1) up to a factor tending to one. Both choices have $t/m\to1$ uniformly. This proves (1).

## A bound on every individual point probability

Let $E_m$ be minus the logarithm of the largest atom of the fair word at $x$. Under the same conditions as (1),

```math
           E_m\ge(1-o(1))\min\left\{\frac{Am}{f},
                                     \frac{2aQ}{5\ln f}\right\}.        \tag{7}
```

Take $w=\frac12\ln f+2\ln\ln f$. At an equal positive pair as before, all the projected points in one modular fiber of the width-$`t`$ cube lie in a translate of $\Gamma_t$ and a ball of radius $\sqrt t/2$ about the projected cube center. Weight that ball by a Gaussian of squared width $e^{2w}/[4e(1+w)]$. Poisson summation bounds the mass on a translate by the centered mass. The weakly stable Gaussian estimate bounds the log number of points by $Ct(1+w)e^{-2w}=o(t/f)$, since $k_t\le t$. If a nonzero signed difference projects to zero, each projected point determines a native value at the marked factor and has fair mass at most $e^{-tA/f}$. Otherwise each has mass $2^{-t}$. Summing within one modular fiber and using $E_m\ge E_t$ proves the first entry of (7). [Gaussian estimate for points in a projected fiber](../../solved-conjectures/research/lehmer-mahler-measure/binary-growth-from-the-order-or-a-moving-rational-return.md#lifting-with-the-observed-atom)

At $k_m=0$ the Euclidean lattice covering theorem gives one integral representative per residue with one-norm at most $C e^w m$. For the uniform word with digits $0,\ldots,L-1$, translate a largest fiber by these $p$ representatives. The resulting sets are disjoint. Adding unit cells puts their union in a cube of side $L$ enlarged by the one-norm ball of radius $C e^w m$. Its volume divided by $L^m$ is at most $\exp[C' m\sqrt{e^w/L}]$, by summing the volumes of its outer coordinate simplices. Choose $L=2^j$ with $e^w f^2(\ln f)^2\le L<2e^w f^2(\ln f)^2$. Thus the largest uniform $L$-digit atom is at most $p^{-1}\exp[O(Q/\ln f)]$. The $j$ independent binary digit planes all taking their respective modal endpoints give an atom of mass at least $e^{-jE_m}$. Since $j=(5/2+o(1))\ln(f)/a$, this proves the second entry in (7). The same bounds hold for every Rényi entropy of the fair binary word, which lies between $E_m$ and $\ln Y_m$. Consequently (2) holds for all these entropies whenever $m=o(nf/\ln f)$, using the same support bound (8) below. [Volume of a cube enlarged by a one-norm ball](../../solved-conjectures/research/lehmer-mahler-measure/binary-growth-from-the-order-or-a-moving-rational-return.md#lifting-with-the-observed-atom)

## Choosing reductions at the degree scale

First suppose $\mathcal D$ is finite. Choose nontorsion units of degrees $d\to\infty$ with $H F(d)\to\mathcal D$, where $H=\ln M(\alpha)$. Put $L=d(\ln d)^4$, and choose a prime $p_0\in[e^L,2e^L]$ by Bertrand's theorem. The logarithm of $|\mathrm{disc}(\mathbb Q(\alpha))|d^d$ is $O(d\ln d)$ by Mahler's discriminant inequality and $H=o(1)$. The degree-one prime ideal estimate on a fixed relative interval below $p_0$ therefore provides at least $\exp[L-O(d\ln d)]$ distinct reducing primes with logarithms $L+O(1)$. This estimate applies to the trivial extension of the field over itself and includes the possible exceptional real zero. Primes at which any of these roots has order at most $2\lceil\log_2p_0\rceil^2$ divide one of the nonzero norms of $\alpha^j-1$ through that bound. Their total number is polynomial in $L$, since each log norm is at most $jH+d\ln2$. Discard them. [Degree-one prime supply including an exceptional zero](../../solved-conjectures/research/lehmer-mahler-measure/a-nearby-smaller-eligible-prime-field-for-a-marked-unit.md#counting-degree-one-primes-in-the-interval) · [Thorner and Zaman, Theorem 1.1 and inequality (1-4)](https://msp.org/ant/2019/13-5/ant-v13-n5-p02-s.pdf)

At each remaining prime take any reduction $x$ of the given unit. For $b\ge1$, the native support and hence its reduction satisfy

```math
                \ln Y_b(x)\le bH+d\ln(2+4b).                          \tag{8}
```

Indeed at an embedding of modulus $r$ all values have magnitude at most $b\max(1,r^{b-1})$. Partition the real coordinates and real and imaginary parts of the complex coordinates into intervals of length $1/2$. Distinct integers of the field in one cell would have a nonzero difference of absolute norm below one. Counting cells gives (8). Here $n\asymp d(\ln d)^4$ and $f\sim F(d)$. Uniformly for $n\le b\le nf$ one has $fd\ln(2+4b)/b=o(1)$. This proves the reverse inequality of (2) for any allowed schedule, even an irregular one. If $\mathcal D=+\infty$, (1) itself gives (2).

For (3), fix $c>\sqrt{2a/\mathcal D}$ and use $r=\lceil c\sqrt f\rceil$. Choose $A<\mathcal D$ such that $Ac^2>2a$. All widths $jn$ for $1\le j\le r$ lie within the first entry of (1), uniformly. It follows that $\sum_{j\le r}\ln Y_{jn}\ge(1-o(1))nA r(r+1)/(2f)>Q$. This proves the upper bound, including for every $c>0$ when $\mathcal D=+\infty$. If $\mathcal D<\infty$ and $0<c<\sqrt{2a/\mathcal D}$, take $r=\lfloor c\sqrt f\rfloor$ at the reductions constructed above. Summing (8) gives

```math
 \sum_{j\le r}\ln Y_{jn}\le nH\,r(r+1)/2+O(rd\ln(nr))
                          =(c^2\mathcal D/2+o(1))n\lt Q.
```

This proves the reverse inequality on intervals containing $\exp[L-o(L)]$ different eligible reducing primes. In particular (2) and (3) survive deletion of $O(X^{1-\epsilon})$ primes per dyad for any fixed $\epsilon>0$. More generally one may delete $O(X\exp[-(\ln X)/(\ln\ln X)^C])$ primes per dyad for any fixed $C>0$ by replacing $L$ by $d(\ln d)^{C+4}$, so $d\ln d=o(L/(\ln L)^C)$ and the same word-count error still tends to zero. The same two estimates show that for each fixed $c>0$, the liminf over primes of the minimum over eligible marks of $Q^{-1}\sum_{j\le\lfloor c\sqrt f\rfloor}\ln Y_{jn}$ equals $c^2\mathcal D/(2a)$, with no clipping at one.

## What counting typical differences saves

For comparison, fix a marked unit of degree $d$. At width $b$ put $A_\sigma=(\sum_{i<b}|\sigma\alpha|^{2i})^{1/2}$ at each embedding. Center a fair binary word at its mean and divide each embedding by $A_\sigma$. Its expected squared Euclidean norm, counting conjugate coordinates separately, is $d/4$. At least half the mass lies in the ball of squared radius $d/2$. Differences between two points there have absolute norm at most $2^{d/2}\prod_\sigma A_\sigma$ by AM–GM. If this is below $p$, distinct native endpoints in the ball stay distinct after reduction; their fair masses are at most $e^{-b I(H)}$. Consequently $Y_b(x)\ge\tfrac12e^{bI(H)}$. This gives a typical-word test with overhead at most $\tfrac12d\ln(2b)$ beyond $(b-1)H$. The embedding variances can give a smaller overhead. [Earlier normalized word-ball and packing bounds](how-separated-binary-blocks-preserve-growth-at-a-prescribed-prime.md#a-common-alphabet-with-controlled-size-at-every-embedding)

The half-logarithm is necessary for typical *norm magnitudes* on the unit circle. Fix a Salem number $\lambda$ of degree $d$, draw $W$ as a difference of independent fair binary words of width $b$, and fix $0<\eta<1$. With probability at least $1-\eta$ for all sufficiently large $b$,

```math
 \ln|N(W(\lambda))|=(b-1)\ln\lambda+\tfrac12(d-2)\ln b
                                                +O_{\lambda,\eta}(1).  \tag{9}
```

For each unit-circle conjugate $z$, $b^{-1/2}W(z)$ tends to a nondegenerate planar Gaussian. The independent centered increments are uniformly bounded before scaling, and the normalized covariance tends to $I_2/4$ by summing the powers of $z^2\ne1$. The two-dimensional Lindeberg theorem applies. At the contracting real place $W(\lambda^{-1})$ tends in law to its infinite random series. Atomlessness follows by restricting to digits at every $`k`$th position with $\lambda^{-k}<1/3$, conditioning on the remaining digits, and using uniqueness of the resulting ternary expansions and the vanishing mass of any prescribed infinite digit sequence. At the expanding place, $\lambda^{1-b}W(\lambda)$ has the same distribution by reversal. A union bound places each of the finitely many normalized absolute values between positive constants with probability at least $1-\eta$, proving (9). There are fixed-Pisot-seed Salem families of unbounded degrees with $|\mathrm{disc}(P)|^{1/d}\asymp d$. Taking the word limit at each degree in such a family preserves (9) even with this high discriminant. Divisibility of these norms by a specified prime remains an additional arithmetic condition. [Discriminants of the fixed-seed Salem construction](../../solved-conjectures/research/lehmer-mahler-measure/the-discriminant-in-the-loss-between-binary-word-lengths.md#salem-numbers-from-a-fixed-pisot-polynomial)
