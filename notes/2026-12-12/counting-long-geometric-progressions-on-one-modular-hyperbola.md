# Counting long geometric progressions on one modular hyperbola

At an odd prime $p$ put $n=\lceil\log_2p\rceil$, $K=2^{\lceil n^{2/3}\rceil}$, and
```math
 I_p=\{z\in\mathbb F_p^\times: |[z]_p|\le p/(2K)\}.
```
Here $[z]_p$ is the least absolute integer representative. For each $y\ne0$ define $T_p(y)$ to be the number of **ordered** geometric progressions of $n$ distinct terms in $I_p\cap(y/I_p)$. Equivalently count $(h,x)$ for which the $n$ points $(hx^j,y/(hx^j))$, $0\le j<n$, all lie in the square $I_p^2$ and the first coordinates are distinct.

Let $`h_*=\inf_\alpha\log M(\alpha)`$ over nontorsion algebraic units; here and below unsubscripted logarithms are natural. For **every choice** of nonzero $y_p$, including the constant $y_p=1$,
```math
   \limsup_{p\to\infty}\frac{\log(1+T_p(y_p))}{\log p}
                        =1-\frac{2h_*}{\log2}.                        \tag{1}
```
The same equality holds after omitting any relative-density-zero set of primes. Thus Lehmer's conjecture is equivalent to an eventual bound $T_p(1)\le p^{1-c}$ for some fixed $c>0$. In discrete logarithms this is a question about ordinary arithmetic progressions of $n$ distinct elements in one explicit symmetric subset of the cyclic group of order $p-1$. If $g$ is any primitive root, that subset consists of the exponents $b$ for which $g^b$ and $g^{-b}$ both belong to $I_p$. Changing primitive root preserves the count.

## How many ratios occur

Write $L=\log p$, $r=1/(2K)$, and for $s>0$ put
```math
       B_x(s)=\{h\in\mathbb F_p:\|hx^j/p\|_{\mathbb R/\mathbb Z}
                  \le s\text{ for all }0\le j\lt n\}.
```
This set includes zero. Call a ratio active if its order is at least $n$ and $B_x(r)$ has a nonzero member. The order requirement means exactly that all the terms of the progression are distinct. At every large prime there are at most $\exp(O(n^{2/3}))$ active ratios.

Indeed the earlier integer recurrence theorem at radius $r_0=1/(2\lceil e^{\sqrt L}\rceil)$ applies since $r<r_0$. A single nonzero sequence at radius $r$ has a bilateral rational extension with a primitive minimal recurrence $P$, monic irreducible of measure below two and degree $d=O(\sqrt L)$. Moreover $P(x)=0\bmod p$. At the narrower radius there is a second elementary degree bound. Take $m=\lceil2 L/\log K\rceil$ and $Q=\lfloor K/(8m)\rfloor$. At large $p$, $(Q+1)^m>p$. Pigeonholing the words on the first $m$ powers with digits through $Q$ gives a nonzero modular relation $F$ of degree below $m$ and coefficient one-norm at most $K/8$. Cancel any initial power of the variable. Every sequence of centered lifts at radius $2r$ obeys this relation over the integers at every available shift: the resulting linear combination is divisible by $p$ and has absolute value at most $p/8$. On the nonzero sequence at radius $r$ these zero values extend bilaterally, because the sequence after applying $F$ still obeys $P$ and has at least $n-m\ge d$ consecutive zero values. Minimality gives $P\mid F$, whence $d=O(n^{1/3})$. Its coefficients have magnitudes at most $2\binom{d}{j}$ by the elementary symmetric polynomial formula and $M(P)<2$. There are consequently at most $\exp(O(n^{2/3}))$ possible polynomials, including the sum over degrees and their at most $d$ roots at $p$. [Single-survivor recurrence and the integer determinant estimate](../../solved-conjectures/research/lehmer-mahler-measure/recovering-a-common-integer-recurrence-from-one-narrow-orbit.md#one-survivor-supplies-the-polynomial)

The same earlier theorem at radius $r_0$ gives, uniformly over the active ratios,
```math
                |B_x(r)|\le |B_x(r_0)|\le
                      \exp\big(L-nh_*+O(\sqrt L\log(2L))\big).        \tag{2}
```
In its formula (1) the cost for a nontorsion unit polynomial is at least $`nh_*`$. A cyclotomic polynomial marking $x$ has degree at least $\varphi(\mathop{\mathrm{ord}}_p x)\ge\sqrt{n/2}$. Indeed $\varphi(u)^2/u\ge1/2$ by the prime-power product formula, and the reduced order divides the conductor. Its degree cost at this radius alone exceeds $n/2$ for large $p$. The cap $L$ also exceeds $`nh_*`$, since Lehmer's explicit degree-ten polynomial has measure $1.1762808\ldots<2^{1/4}$. [Uniform one-interval count, equation (1)](../../solved-conjectures/research/lehmer-mahler-measure/recovering-a-common-integer-recurrence-from-one-narrow-orbit.md) · [The degree-ten example](https://annals.math.princeton.edu/wp-content/uploads/annals-v166-n2-p02.pdf#page=2)

## Reciprocal pairs at each active ratio

All centered lift vectors for $B_x(2r)$ belong to the real subspace satisfying the recurrence $F$ throughout the word. Its dimension is $\deg F<m$, since its leading coefficient determines every subsequent term from the initial values. These vectors, divided by $p$, have maximum norm at most $2r$. A maximal subset at pairwise distances greater than $r$ has size at most $5^m$, by comparing disjoint balls of radius $r/2$ in this subspace with a ball of radius $5r/2$. Every remaining vector is within $r$ of a selected vector, so their frequency difference belongs to $B_x(r)$. The same argument works at half the scale. In particular
```math
         |B_x(2r)|\le 5^m|B_x(r)|,\qquad
         |B_x(r)|\le 5^m |B_x(r/2)|.                                  \tag{3}
```

For clarity write $B=B_x(r)$, $B^+=B_x(2r)$ and $B^-=B_x(r/2)$. Use unnormalized additive convolution on $\mathbb F_p$. The function $`W^+=\mathbf1_{B^+}*\mathbf1_{B}/|B|`$ is one on $B$, has values in $[0,1]$ and mean $|B^+|/p$. The sum of the absolute values of its normalized additive Fourier coefficients is at most $\sqrt{|B^+|/|B|}$ by Parseval and Cauchy–Schwarz. In the other direction $`W^-=\mathbf1_{B^-}*\mathbf1_{-B^-}/|B^-|`$ is at most $\mathbf1_B$, has mean $|B^-|/p$, and has Fourier coefficients of absolute sum one.

For either function $W$ and any $u\ne0$ the complete character sum estimate gives
```math
 \left|\sum_{z\ne0}W(z)W(u/z)-(p-1)(\mathbb E W)^2\right|
                       \le 2\sqrt p\,\|W\|_A^2 .
```
The constant term is explicit. With just one nonzero Fourier index the sum is $-1$, and with two nonzero indices it is a complete Kloosterman sum. [Weil bound and its application to reciprocal frequency pairs](../../solved-conjectures/research/lehmer-mahler-measure/how-the-original-binary-support-bounds-low-loss-frequency-counts.md#individual-frequencies-and-every-prescribed-nonzero-product)

For the specified ratio $x$, a progression lies in $I_p\cap(y/I_p)$ exactly when $h\in B$ and $y x^{1-n}/h\in B$, with $h\ne0$. The factor $x^{1-n}$ reverses the order of the reciprocal progression. Thus the contribution of this ratio is bounded above by
```math
                      5^{2m}|B|^2/p+2\sqrt p\,5^m
```
and below by $(p-1)(|B^-|/p)^2-2\sqrt p$, uniformly in $y$. By (2) and the count of active ratios, summing the upper bounds gives
```math
            T_p(y)\le p^{1-2h_*/\log2+o(1)}+p^{1/2+o(1)} .
```
The first exponent exceeds $1/2$ by the verified degree-ten example. All estimates through this upper bound hold at every sufficiently large prime.

## Matching lower count

Take a fixed nontorsion unit $\alpha$ with $H=\log M(\alpha)<(\log2)/4$. On a positive proportion of primes in every sufficiently large dyad there is a reduction $x$ of order at least $n$. One may take completely split primes in the fixed normal closure, discarding those dividing any nonzero norm $N(\alpha^j-1)$ for $1\le j<n$. Their product in a dyad has logarithm polynomial in $\log p$, by bounding each conjugate, so the discards have density zero.

We record an elementary way to lower-bound $|B^-|$ on this fixed source. Take $t=\lceil100 r^{-2}\log p\rceil$ independent copies of the ordinary binary sum. Their sum has digits through $t$. At a fixed unit of degree $d$, the support is at most $(Ctn)^d M(\alpha)^{n-1}$ by algebraic norm packing in scaled embedding coordinates, and reduction can only decrease it. Its collision probability is at least the reciprocal of its support; by Parseval this probability is $\mathbb E_h U_x(h)^{2t}$, with $U_x(h)=\prod_{j<n}|\cos(\pi h x^j/p)|$. Outside $B^-$ one factor costs at least $\pi^2r^2/8$ in negative logarithm, since $`-\log|\cos(\pi v)|\ge\pi^2\|v\|^2/2`$. Hence the contribution from outside $B^-$ is at most $p^{-2}$. We have $\log(tn)=O(n^{2/3}+\log n)=o(n)$, and obtain
```math
                       |B^-|\ge p^{1-H/\log2-o(1)} .
```
[Native support estimate and split-prime reduction](../../solved-conjectures/research/lehmer-mahler-measure/the-mahler-exponent-for-growing-digit-alphabets-at-every-prime.md#sharpness-on-a-positive-proportion-of-primes)

The reciprocal-pair lower bound now exceeds $p^{1-2H/\log2-o(1)}$ because $1-2H/\log2>1/2$. It holds simultaneously at every nonzero $y$ on all these primes. Taking fixed $H$ arbitrarily close to $`h_*`$ proves (1), including its density-one assertion.

## A bound at every prime using only a finite degree range

More generally, take any $f=f(n)\to\infty$ with $f\le n^{1/3}$, and put $K=2^{\lceil n/f\rceil}$. The same exponent (1) holds. Indeed the pigeonhole relation now has degree $O(f)$, giving $\exp(O(f^2))$ active ratios; the larger interval of radius $r_0$ still gives (2), and $\log K=o(n)$ still gives the fixed-source lower bound. In particular $f=n^{1/3}$ is the original choice.

There is an unconditional saving at each prime in this degree range. For absolute $c>0$ and all sufficiently large $p$,
```math
       \max_{y\ne0} T_p(y)
          \le p\exp\!\left[-c n
                 \left(\frac{\log\log f}{\log f}\right)^3\right].       \tag{4}
```
To see this, each active ratio has a monic unit recurrence of degree $d=O(f)$ that reproduces the entire ordinary binary partition at the larger radius $r_0$. The recurrence is noncyclotomic since its reduced order is at least $n$. Its log measure satisfies $H\gg(\log\log f/\log f)^3$ by Dobrowolski's theorem, with bounded degrees covered by finiteness. The native dissociation estimate gives at least $c_1 n\min(1,H)$ positions supporting distinct binary sums. Thus the full binary endpoint set $S$ has size at least $\exp(c_2 nH)$, using $H<\log2$. For every $h\in B_x(r)$ the phase of every member of $S$ is within $nr$ of an integer, so $|\sum_{s\in S}\exp(2\pi ihs/p)|\ge |S|/2$. Parseval yields $|B_x(r)|\le4p/|S|$. Substituting in the reciprocal-pair upper bound proves (4): the $O(f^2)$ in its log error is $o(n(\log\log f/\log f)^3)$ throughout this range. [Exact binary partition from one nonzero start](../../solved-conjectures/research/lehmer-mahler-measure/recovering-a-common-integer-recurrence-from-one-narrow-orbit.md#the-ordinary-subset-sums-at-this-multiplier) · [Native dissociation at every width](../../solved-conjectures/research/lehmer-mahler-measure/periodic-dissociated-powers-and-the-mahler-gap.md) · [Dobrowolski's degree bound](https://doi.org/10.4064/aa-34-4-391-401)

An observed count also gives an upper bound on the measure of one actual recurrence. If $T=T_p(y)\ge p^{1/2+\epsilon}$ for fixed $\epsilon>0$, then at least one progression in the count has ratio $x$ and monic nontorsion minimal recurrence $P$ with
```math
       n\log M(P)+(\deg P)\log K
                \le \tfrac12\log(p/T)+O_\epsilon(f^2+f\log n).         \tag{5}
```
Choose a ratio with maximum contribution. After division by the number of active ratios, its contribution still exceeds the square-root error by a power of $p$. The bound for that single ratio, namely $`5^{2m}|B_x(r)|^2/p+2\sqrt p\,5^m`$, gives $\log |B_x(r)|\ge(\log T+L)/2-O(f^2)$. Apply the centered-interval estimate at aperture $\log(2K)$ to this ratio. Its additive error is $O(f\log n)$ and it gives a marked irreducible factor with the cost on the left of (5). Since the cost is at most $(1/4-\epsilon/2)L+o(L)$, this factor has measure below two, nonzero endpoints, and degree $O(f)$. It is a unit after normalizing its sign. It equals the recurrence recovered from the progression: two distinct such factors would have a nonzero resultant divisible by $p$, whereas their degrees $O(f)$ and coefficient bounds $2^{O(f)}$ give a Sylvester determinant of log magnitude $O(f^2+f\log(2f))=o(L)$. [Count at the measured aperture, equation (1)](counting-the-dilations-that-put-the-power-orbit-in-a-short-arc.md)

The fixed power saving required by Lehmer would replace the decaying coefficient in (4) by a positive constant for one such growing $f$.
