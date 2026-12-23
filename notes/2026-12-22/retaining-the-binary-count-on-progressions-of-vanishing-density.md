# Retaining the binary count on progressions of vanishing density

## The scale in terms of the observed count

Let $p$ be prime, $`n=\lceil\log_2 p\rceil`$, and $x$ a nonzero residue of order at least $n$. Use $S(I)$ for the log number of distinct ordinary binary sums of the $x^i$ on a set $I\subseteq[0,n)$, and $E(I)$ for minus the log largest probability with independent fair bits. At bit length $n=2^j$ put

~~~math
              s_j=\min_{p,x}\frac{S([0,n))}{n}.
~~~

Take the first prime $q>n$ and a uniform nonzero step $a\bmod q$. For sets of positions use

~~~math
        P(u,t)=\{i\in[0,n): i\bmod q\in u+a[0,t)\bmod q\},
                  \qquad \theta=t/q .
~~~

The translation $u$, length $t$ and deletions inside $P(u,t)$ can all depend on $a$. For $`0<s\le1`$ put

~~~math
        L(s)=\ln(\mathrm e/s),\qquad r(s)=\min(1,s L(s)^{36}).
~~~

Write $`r_j=r(s_j)`$.

**Theorem.** Suppose uniform exponential growth fails. Then $`s_j\to0`$. On a set of indices $j$ of natural density one, for **every** minimizing input, with probability tending to one over the step, simultaneously for $`r_j/2\le t/q\le1`$, every translation and every nonempty $I\subseteq P(u,t)$,

~~~math
 \boxed{\begin{aligned}
     |P(u,t)|&=(1+o(1))\theta n,
     \\ E(I)&\ge(1-o(1))\frac{|I|}{\theta n}\,n s_j,
     \\ E(P(u,t))&=(1+o(1))n s_j,\qquad S(P(u,t))=(1+o(1))n s_j .
 \end{aligned}}                                                       \tag{1}
~~~

The probability bound is uniform for each input separately. The middle bound holds at **every** eligible input on those indices. In particular the entire log count is retained up to relative error tending to zero using only $`s_j^{1-o(1)}n`$ positions. Even the best choice of positions requires at least $`(1-o(1))n s_j/\ln2`$ bits to retain that much.

At the threshold $`r_j`$ the rate under test is $`s_j/r_j=L(s_j)^{-36}`$ when $`s_j`$ is small. It exceeds $`s_j^\epsilon`$ eventually for **every** fixed $\epsilon>0$. The [fixed multiple test](the-sharp-abel-constant-for-progressions-after-arbitrary-erasures.md#ordinary-and-abel-means-at-the-original-bit-length) used rates $`A s_j`$ with $A$ fixed. We give an ordinary Abel and Tauberian formulation below.

The [constant-factor estimate](retention-at-a-constant-times-the-log-count.md) below the logarithmic scale applies to minimizing inputs with the same prime $q$. It also covers all inputs if the auxiliary prime is enlarged.

## An interval concentration estimate

Let $\mu$ be a nonnegative measure on $`\mathbb F_q^\times`$ of total mass at most one. For each nonzero $\xi\bmod q$ let $`\ell_\xi`$ be the Euclidean length of a shortest nonzero vector of

~~~math
                  \Lambda_\xi=\{(c,d)\in\mathbb Z^2:d=\xi c\bmod q\}.
~~~

Form the sum

~~~math
                  V=\sum_{i,j\ne0}\frac{\mu(i)\mu(j)}{\ell_{j/i}} .
~~~

Use a uniform nonzero $b\bmod q$ to dilate $\mu$, writing the resulting measure as $`\mu_b`$. For any interval $J$ of $t$ consecutive residues containing zero,

~~~math
                  \mathop{\mathrm{Var}}_b\mu_b(J)\ll\theta V.             \tag{2}
~~~

Indeed take the interval of $t$ consecutive integers representing $J$ and containing zero. For a pair $i,j$, the two images in its square give nonzero points of $`\Lambda_{j/i}`$, each determining $b$. With $`\ell=\ell_{j/i}`$ their number is at most

~~~math
                             t^2/q+O(t/\ell).
~~~

If $\ell>\sqrt2 t$ there are no such points. Otherwise enlarge the integer interval by half a unit at each end. Slice the square along lines parallel to a shortest lattice vector. Their transverse spacing is $q/\ell$, and the chord lengths have total variation $O(t)$ since they increase and then decrease. Consequently the sum of chord lengths divided by $\ell$ is at most the area divided by $q$ plus $O(t/\ell)$, by the Riemann sum error for bounded variation. The extra one point per line costs $O(1+t\ell/q)=O(t/\ell)$, using $\ell\ll\sqrt q$ by pigeonholing pairs in a square of side $\lceil\sqrt q\rceil$. Divide by $q-1$ and subtract $((t-1)/(q-1))^2$ to bound the covariance by $O(\theta/\ell)$. Summation proves (2), including the coincident pairs.

For $`0<\epsilon<1/2`$ and $\theta\le(1-\epsilon)\delta$ with $`0<\delta\le1`$ this gives

~~~math
    \Pr_b\{\exists J\ni0,\ |J|=t,\ \mu_b(J)\ge\delta\}
                    \ll \epsilon^{-3}\theta V/\delta^2 .              \tag{3}
~~~

Group the possible left endpoints in blocks of size $\max(1,\lfloor\epsilon t/4\rfloor)$. Each block is covered by a single enlarged interval of length at most $(1+\epsilon/4)t$. This requires $O(1/\epsilon)$ intervals. Each has expected mass at most $(1+\epsilon/4)\theta$, so use (2) and Chebyshev. The requirement that the interval contain zero avoids a factor $1/\theta$ in (3).

## A logarithmic bound for the variance factor

For the measure from the [Blaschke coefficients (4)](the-sharp-abel-constant-for-progressions-after-arbitrary-erasures.md#a-single-sequence-of-weights-for-all-the-masks), let $H$ be the log measure of the unit, $N=1/H$ and $L=\ln N$. We suppose $H\to0$ and $N\ll(\ln q)^3$. We claim

~~~math
                    \boxed{\displaystyle V\ll H L^{35}.}            \tag{4}
~~~

The proof uses short multiplicative ratios as in [Bloom and Walker's work on GCD sums](https://arxiv.org/abs/1806.07849). We give the moment argument here for a finite prime cycle. Additive structure is used twice, first to interpret short ratios over the integers and then to bound their multiplicities.

### A positive operator for short ratios

Use counting measure on $`\mathbb F_q^\times`$. Let $`U_a`$ permute coordinates by multiplication by $a$. Set $R=\lceil N\rceil$ and define

~~~math
       T=\sum_{1\le u,v\le R}
                \frac{U_{u/v}+U_{-u/v}}{\sqrt{uv}} .
~~~

This is positive semidefinite, being $`B^*(1+U_{-1})B`$ with $`B=\sum_{u\le R}U_u/\sqrt u`$. Every pair with $`\ell_{j/i}\le R`$ is included with weight at least $`1/\ell_{j/i}`$. The remaining pairs cost at most $1/R$ in total. Consequently $V\le H+\langle\mu,T\mu\rangle$.

Write $`t_k(\xi)`$ for the coefficient of $`U_\xi`$ in $T^k$. For every fixed positive integer $k$,

~~~math
          t_k(1)\ll_k L^{k^2},\qquad
           \sum_\xi t_k(\xi)^2=t_{2k}(1)\ll_k L^{4k^2}.               \tag{5}
~~~

Indeed $`2R^{2k}<q`$ eventually, so equality of products for the identity coefficient is integer equality. This coefficient is at most $`2^k\sum_{m\le R^k}d_k(m)^2/m`$, where $`d_k(m)`$ counts ordered factorizations into $k$ positive integers. We have $`d_k(m)^2\le d_{k^2}(m)`$, since two factorizations can be realized as the row and column products of a matrix by distributing each prime's exponents with those prescribed margins. The harmonic sum is at most $(1+k\ln R)^{k^2}$. Inversion symmetry gives the second bound.

For any real vector $f$, the power mean inequality in an orthonormal eigenbasis gives

~~~math
        \langle f,T f\rangle
                  \le \|f\|_2^{2-2/k}\langle f,T^k f\rangle^{1/k}.
~~~

The part of $\mu$ with entries at most $N^{-9/8}$ therefore has quadratic form $O(N^{-1})$, using $k=16$, its squared norm at most $N^{-9/8}$ and the bound $`t_{16}(\xi)\le t_{16}(1)`$ by positivity and constant diagonal. Indeed $N^{-(9/8)(15/16)} L^{16}=o(N^{-1})$. We work on the larger entries in what follows. Different pieces can be added with the triangle inequality for $`\|T^{1/2}f\|_2`$.

### Large coefficients have many additive quadruples

Use $`g=1-\overline{B_0(0)}B_0`$ from the [weight construction](the-sharp-abel-constant-for-progressions-after-arbitrary-erasures.md#a-single-sequence-of-weights-for-all-the-masks), writing $`B_0`$ for the Blaschke product. With $c=1-e^{-2H}$, the function $`P=|g|^2/c`$ on the circle has mean one, $0\le P\ll N$, and

~~~math
       \mu(i)=\frac{c}{1-c}|\widehat P(i)|^2
                     \quad(1\le i\lt n)
~~~

with no other support since $q>n$. This follows from $`|g|^2=2\Re g-c`$. Group entries in levels $`\tau/N<\mu(i)\le2\tau/N`$ with dyadic $\tau\gg N^{-1/8}$ and $\tau\ll1$, truncating the last level at the cutoff. Every coefficient on a level has $`|\widehat P(i)|\gg\sqrt\tau`$.

Every subset $A$ of this level has integer additive energy

~~~math
     E_+(A)=\#\{(a,b,c',d)\in A^4:a+b=c'+d\}
                       \gg \tau^2 |A|^4/N .
~~~

Indeed choose phases of the exponential sum on $A$ so that its integral against $P$ is $`\gg\sqrt\tau |A|`$. Its fourth moment against $P$ is at least the fourth power of that integral and at most $`\|P\|_\infty E_+(A)`$ by expansion.

We also need to interpret congruences on this level. Take a maximal subset $D$ with no nontrivial sum equal to zero with coefficients in $`\{-1,0,1\}`$ over the integers. Then $`|D|\ll L/\tau`$. Here are details of the usual large spectrum argument. Choose real parts $`f_i`$ of phased characters with $`\int P f_i\ge c_0\sqrt\tau`$ on $D$ for an absolute $`c_0>0`$. For $`0<t<1/2`$ the product of the $`1+t f_i`$ has mean one, by the choice of $D$. Since $`e^{t f_i}\le (1+t f_i)e^{2t^2}`$, Jensen gives

~~~math
       \exp(c_0 t\sqrt\tau |D|)
                   \le \int P\exp(t\sum_{i\in D} f_i)
                   \le \|P\|_\infty\exp(2t^2|D|).
~~~

Take $t$ a sufficiently small constant times $\sqrt\tau$. Every level element is a signed sum of distinct members of $D$ by maximality.

Fix $k=17$. There exists a nonzero multiplier modulo $q$ sending the whole level into signed representatives of absolute value below $q/(4R^k)$. Indeed for nonempty $D$ subdivide each coordinate modulo one into $`\lceil 8|D|R^k\rceil`$ equal intervals. The number of boxes for the vectors $`(bi/q\bmod1)_{i\in D}`$ is at most $`\exp(O(N^{1/8}L^2))<q`$, by $N\ll(\ln q)^3$. Subtract two of the $q$ multipliers in the same box and use the signed representations. Thus original integer equalities of two sums of two elements still hold over the integers after this dilation. Also each short congruence $u i=v j\bmod q$ with $`|u|,|v|\le R^k`$ holds as an integer equality on the new representatives. Denote the image of a subset $A$ by $`A^*`$.

### Estimating a level by its pieces

Start with one level. When the remainder has size $m$, put $K=C N/(\tau^2 m)$ for a sufficiently large absolute $C$. Extract disjoint pieces until at least half this remainder is removed. At each extraction the current set has energy at least its cubed size divided by $K$, by the preceding lower bound. By [Reiher and Schoen, Theorem 1.2](https://arxiv.org/pdf/2308.10245#page=2), one can take a piece $A$ with

~~~math
                   |A|\gg m/\sqrt K,\qquad
                       |A-A|\ll K^4 |A| .
~~~

Consequently $`|A+A|\ll K^8 |A|`$. To see the sum bound, choose a nonempty $X\subseteq -A$ minimizing $`D'=|X+A|/|X|`$. Then $`D'\le |A-A|/|A|`$ and $`|X+A+A|\le D' |X+A|`$. For the last inequality form $X+A$ as a union of translates of $X$ one at a time. If a translate overlaps the previous union in $Y$, the increase in the size of the sum of the union with $A$ is at most $`|X+A|-|Y+A|\le D'(|X|-|Y|)`$ by minimality. Sum these increments. This proves the claim since $A+A$ has a translate inside $X+A+A$.

We have $`|A^*+A^*|\le |A+A|`$. Split $`A^*`$ by sign and reflect each negative part. Each resulting positive set $Z$ therefore satisfies

~~~math
            E_\times(Z):=\sum_{r\in\mathbb Q}
                \#\{(i,j)\in Z^2:j/i=r\}^2
                         \ll K^{16}|A|^2 L .
~~~

Here we used [Solymosi's multiplicative energy bound](https://arxiv.org/pdf/0806.1040#page=3). Indeed for slopes of multiplicity between $M$ and $2M$, order the rays through $Z\times Z$. Each pair of consecutive rays contributes at least $M^2$ distinct vector sums between them. These angular regions are disjoint and all sums are in $(Z+Z)^2$. A single ray costs at most $`|Z|^2`$. Summing dyadically gives the stated estimate, since $`|Z|\le |A|\ll N/\tau`$.

Let $f$ be the portion of the original weights corresponding to this sign part. The support of $`t_k`$ consists of signed ratios of height at most $R^k$, mutually distinct modulo $q$ when distinct as rational numbers. For a represented ratio, every pair contributing to the correlation of $f$ at that ratio gives a pair in $Z$ of the same rational ratio by the dilation. Hence Cauchy–Schwarz and (5) give

~~~math
     \langle f,T^k f\rangle
       \ll (\tau/N)^2 L^{2k^2}\sqrt{E_\times(Z)}
       \ll (\tau/N)^2 |A| K^8 L^{2k^2+1/2}.
~~~

Since $`\|f\|_2^2\le4(\tau/N)^2 |A|`$, the power mean inequality gives

~~~math
       \langle f,T f\rangle\ll
                   (\tau/N)^2 |A| K^{8/k}L^{2k+1/(2k)}.
~~~

There are $O(\sqrt K)$ pieces and at most two signs per piece in this round. Adding the norms and applying Cauchy–Schwarz, the quadratic form on the whole round is at most

~~~math
    O\left((\tau/N)^2 m K^{1/2+8/k} L^{35}\right)
                         \ll N^{-1} K^{-1/34}L^{35},
~~~

since $k=17$. At each new round $K$ at least doubles. Initially $K\gg1/\tau$ since the mass is at most one. Thus the square roots of these bounds sum geometrically, first over the rounds and then over the dyadic levels. Including the small entries proves (4).

## Back to progressions in the word

Write $h=h(n)$ for the least positive log Mahler measure through degree $n$ among algebraic units. We prove an unconditional estimate along any sequence with $h\to0$. For any fixed $K>35$ and fixed $`0<\epsilon<1/2`$, with probability tending to one every nonempty mask in every translate satisfies

~~~math
     \boxed{\displaystyle
        \frac{E(I)}{|I|}>(1-\epsilon)\frac{h}{\theta}
            \qquad\left(h L(h)^K\le\theta\le1\right).}           \tag{6}
~~~

Fix a length first and put $w=(1-\epsilon)h/\theta$. If any nonempty mask at this rate exists in the word, the [common sequence of weights (3)–(5)](the-sharp-abel-constant-for-progressions-after-arbitrary-erasures.md#a-single-sequence-of-weights-for-all-the-masks) gives a unit of log measure $h\le H\le v=(1+o(1))w$ and weights $\nu$ of mass at most one on $[1,n)$ with $`\max_i\nu(i)\ll H`$. These are fixed before the random step. Put $\mu=\nu$ on the nonzero residues modulo $q$. The [degree lower bound (1)](the-next-term-in-the-prime-cycle-growth-bound.md#the-bound-at-every-prime) gives $1/H\le 1/h\ll(\ln q)^3$. Both $H$ and $w$ tend uniformly to zero in the range under consideration. Thus (4) applies.

If any of these masks lies in $P(u,t)$, the weight estimate forces an interval of length $t$ containing zero after dilation by $b=a^{-1}$, with mass at least

~~~math
        \delta=\frac{\exp(2H)-1}{\exp(2v)-1}
              \ge (1+\epsilon/2)\theta H/h
~~~

eventually. This uses differences from a position of the mask, so zero belongs to the interval even when $u$ was chosen after the step. Use (3) with a slightly smaller tolerance. For this length the failure probability in (6) is at most

~~~math
        O_\epsilon\left(
        \frac{h^2}{\theta H}L(H)^{35}\right)
           \ll_\epsilon \frac{h}{\theta}L(h)^{35}.
~~~

For the simultaneous result use a multiplicative grid in $t$ of ratio $1+\epsilon/4$, starting at $\lceil qh L(h)^K\rceil$ and including $q$. The starting size tends to infinity, so rounding up costs a factor $1+o(1)$. Every mask fits in the next larger interval with the same initial residue. Use tolerance $\epsilon/2$ on the grid. Summing the geometric bound costs at most

~~~math
              O_\epsilon\left(L(h)^{35-K}\right)=o(1).
~~~

This proves (6). It gives the sharp first-order lower rate down to every fixed $K>35$.

## Why the reference can use ordinary subset sums

Under failure, the [fixed-unit argument](an-abel-bound-for-the-first-slow-progression-of-rows.md#the-two-directions-of-the-test) gives $`s_j\to0`$. At a minimizing input apply the common lift and (3) of the [weight construction](the-sharp-abel-constant-for-progressions-after-arbitrary-erasures.md#a-single-sequence-of-weights-for-all-the-masks) with $`w=s_j`$. This gives $`h(2^j)\le(1+o(1))s_j`$. Write $`H_j=h(2^j)`$ and $`l_j=\lceil12\log_2 j\rceil`$. In the other direction the [comparison and telescoping argument (8)–(9)](the-sharp-abel-constant-after-shuffling-and-erasing.md#the-limiting-abel-constant) gives

~~~math
            s_j/H_j\le H_{j-l_j}/H_j+o(1),\qquad
            \sum_{j\ \mathrm{large}}\frac{(H_{j-l_j}/H_j)^{1/3}-1}{j}
                    <\infty .
~~~

Consequently $`s_j/H_j\to1`$ on a set of natural density one. For example, the nonnegative summands before division by $j$ have mean tending to zero. On each dyadic block $[2^k,2^{k+1})$ discard those exceeding the square root of that block's mean, retaining the whole block for zero mean. The discarded proportions tend to zero.

On the remaining set $`L(s_j)=L(H_j)+o(1)`$ since the two logs differ by $o(1)$. Take $`35<K<36`$ in (6). Then $`r_j/2\ge H_j L(H_j)^K`$ eventually. Letting the tolerance decrease slowly gives the middle inequality of (1).

For the size assertion, dilate the uniform probability measure on $[0,n)$ by $b$. The expected absolute value of any one nonconstant Fourier coefficient is at most $\sqrt{2/n}$ by orthogonality. For a cyclic interval the coefficients of its indicator at nonzero frequencies $k$ have absolute value $O(1/\min(k,q-k))$ under normalization by $q$, by geometric summation. Fourier inversion therefore gives

~~~math
      \mathbb E_a\sup_{u,t}
        \left|\,|P(u,t)|/n-t/q\,\right|\ll\ln q/\sqrt n.
~~~

This is $`o(r_j)`$ by $`q<2n`$ and the degree bound. Markov's inequality gives the size assertion. At a minimizing pair the inequalities $`E(P)\le S(P)\le n s_j`$ follow by the peak bound and padding. This completes (1).

## A bounded series and its Tauberian converse

For any fixed cap $\lambda>0$ set $`w_j=\min(\lambda,s_j/r_j)`$. Let $`J_a`$ be the first length $t$ for which some translated $P(u,t)$ contains a nonempty $I$ with $`S(I)\le w_j|I|`$. Use $`J_a=\infty`$ if there is none. For fixed $y>0$ put

~~~math
       B_j(y)=\max_{p,x}\frac1{q-1}\sum_{a\ne0}
                             \exp(-y J_a/(q r_j)),\qquad
        \mathcal B_y(z)=(1-z)\sum_{j\ge4} B_j(y) z^j .
~~~

Each coefficient is between zero and one and uses only the ordinary counts in finite groups. We have

~~~math
 \boxed{\begin{aligned}
        \lim_{z\uparrow1}\mathcal B_y(z)
          &=\lim_{m\to\infty}\frac1m\sum_{4\le j\le m}B_j(y)
          \\ &=
           \begin{cases}
             e^{-y} &\text{under failure, for every fixed cap},
             \\ 0      &\text{under uniform growth, for all sufficiently small caps}.
           \end{cases}
 \end{aligned}}                                                       \tag{7}
~~~

Under failure eventually $`w_j=s_j/r_j`$. At any minimizing input averaging translates at $`t=\lceil q r_j\rceil`$ gives one containing at least $`n r_j`$ positions for each step. Padding shows $`J_a\le\lceil q r_j\rceil`$. Conversely fix $`0<\tau<1/2`$. At every input on the density-one indices, (1) at $`t=\lfloor(1-\tau)q r_j\rfloor`$ excludes $`J_a\le t`$ with probability tending to one. Indeed every earlier witness would still fit at length $t$, where the lower bound exceeds $`w_j`$. Since $`q r_j\to\infty`$, this gives $`B_j(y)\to e^{-y}`$ on those indices, by taking $\tau$ to zero. Boundedness gives the ordinary mean. Under uniform growth use the [covering estimate](the-sharp-abel-constant-after-shuffling-and-erasing.md#reducing-the-set-of-possible-witnesses) to exclude all witnesses when $192\lambda$ is below the growth lower bound.

For completeness the two averaging procedures in (7) determine one another even without the concentration argument. Extend the coefficients by zeros for $`j<4`$. A Cesàro limit implies the Abel limit by summing the partial sums against $(1-z)^2 z^m$. Conversely suppose the Abel limit is $b$. On $[0,1]$ place mass $`B_j(y)e^{-j/m}/m`$ at $e^{-j/m}$ for each $j$. The moment of order $k\ge0$ tends to $b/(k+1)$ by evaluating the Abel limit at $z=e^{-(k+1)/m}$. The total masses are bounded. Polynomial approximation therefore gives convergence on continuous tests to $b$ times Lebesgue measure. Approximate $`\mathbf 1_{[e^{-1},1]}(x)/x`$ from above and below by continuous functions, with arbitrarily small integral difference. This recovers precisely the ordinary mean through $m$, with limit $b$.

In particular for $y=1$ a strict upper limit below $1/\mathrm e$ for one cap would prove uniform growth. The estimate (6) still needs a factor diverging with $1/h$ in the number of positions relative to $nh$. Neither (6) nor the Tauberian passage supplies that strict bound.
