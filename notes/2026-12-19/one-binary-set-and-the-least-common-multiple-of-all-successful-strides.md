# One binary set and the least common multiple of all successful strides

Keep one prime, one multiplier $y$ and one ordinary binary set $B$. For each stride $k$ ask whether a $`k`$th root of $y$ sends $B$ into large intersection with a translate of itself. The roots can be chosen independently. The degree bound involves the **least common multiple** of all the successful strides. In the small-rate regime below, some stride at most $O(\ln\ln n)$ must fail at every sufficiently large prime of bit length $n$, using the same $B$ throughout.

## A simultaneous test in the prime cycle

Fix a nonempty finite set $\mathcal K$ of integers at least two and put

~~~math
      W=1+\sum_{k\in\mathcal K}(k-1),\qquad
      L=\mathop{\mathrm{lcm}}\{k:k\in\mathcal K\}.
~~~

Take $n=\lceil\log_2p\rceil$ for a prime $p$, any positive integer $m\le n$ and any residue $y$ of order at least $m$. Put $R=\max(1,mW/n)$. Set

~~~math
     B=\left\{\sum_{i=0}^{m-1}\epsilon_i y^i:\epsilon_i\in\{0,1\}\right\},
     \quad \rho=\frac{\ln|B|}{m},\qquad 0<\rho R\le10^{-30}.
~~~

Define the overlap at stride $k$ by

~~~math
       U_k=\max_{x^k=y,\ z\in\mathbb F_p}
                            |B\cap(z+x\cdot B)| .
~~~

Use $U_k=1$ if no such root exists. The dot denotes scalar multiplication. Define $H_D$ as the least log Mahler measure of a nontorsion algebraic unit of degree at most $D$, or infinity when there is none. Write $h=\inf_D H_D$.

**Theorem 1.** With $D_0=\lfloor 4m\rho/\ln(1/\rho)\rfloor$ and $t=\ln(1/\rho)/(100\rho R)$ one has

~~~math
    \boxed{\displaystyle
       \min_{k\in\mathcal K}\frac{\ln U_k}{\ln|B|}>2 e^{-t}
                       \quad\Longrightarrow\quad
                          L H_{D_0}<\rho .}                           \tag{1}
~~~

The same holds for any nonempty subcollection with the lcm taken over that subcollection. This gives an unconditional obstruction at **every** prime. For $0<\eta\le10^{-30}$ there is also an exact converse when the prime is free to vary,

~~~math
 \boxed{\displaystyle
   \begin{gathered}
    \text{Some permitted input with }m=\lfloor n/W\rfloor,\quad
      \eta/3\le\rho\le\eta,\quad
           U_k^2>|B|\ \text{for all } k\in\mathcal K
     \end{gathered}
      \ \Longleftrightarrow\ L h<\eta .}                              \tag{2}
~~~

On the right-hand condition, the left side holds at arbitrarily large primes, with the minimum in (1) approaching one. There is a second version of (2) on **all $n$ sites**. Replace $m=\lfloor n/W\rfloor$ by $m=n$ and replace $\eta$ by $\eta/W$ on both sides. Thus the exact cutoff for that test is $WLh<\eta$. Either version still holds if the input must provide one residue $u$ with $y=u^L$, and use the prescribed roots $u^{L/k}$ in place of the maxima over roots.

For a single stride at $m=\lfloor n/W\rfloor$ the [one-intersection theorem](the-exact-stride-cutoff-for-one-affine-intersection-at-full-width.md#the-finite-test) already gives this cutoff. Taking separate lifts there would charge only the largest stride.

## Why all the roots can be taken in one field

Use the [lattices and estimates (9) and (10)](the-exact-stride-cutoff-for-one-affine-intersection-at-full-width.md#from-a-single-small-class-to-the-whole-word) at $y$ with width $m$. Denote the small-threshold lattice by $N$, of codimension $D$, and the primitive gcd of its rows by $F$. Thus $F$ is monic with unit constant term, $D\le D_0$, and

~~~math
             H_F+\frac D{4m}\ln(1/\rho)\le\rho,\qquad
                          H_F=\ln M(F).
~~~

Its irreducible factors reducing to zero at $y$ are nontorsion. Only $m\le n$ and the order bound on $y$ are needed here.

Take a maximizing root $x_k$ for each success. Write $M_k=M(x_k,km,t)$ and $F_k$ for its monic gcd, in the variable $X$. The lattice contains the $k$ copies of $N$ on the residue classes modulo $k$. Thus $F_k$ divides $F(X^k)$ over the rationals, so is integral with unit constant term. The embedding and projection arguments require only $t\ge\sigma=150\rho$. We allow $km>n$ and do not assume the order of $x_k$ reaches $km$. Saturation will follow from one combined determinant estimate.

### An equation connecting each root to the original multiplier

Choose one pair of representatives $u,v$ for each of the $U_k$ points of the maximizing intersection. Thus $u(y)-x_k v(y)$ is fixed. Subtract any fixed representative pair, putting the differences on the two classes $0,1$ in width $km$. These vectors are in the modular kernel, have norm at most $\sqrt{2m}$ and are supported on $2m$ positions. By the [projection count in the proof of (5)](the-exact-stride-cutoff-for-one-affine-intersection-at-full-width.md#counting-the-exceptions-to-exact-lifting), they have at most $|B|^{2e^{-t}}$ projections off $M_k$. This count precedes any use of independence over a field. It uses $40t e^{-2t}\le \rho e^{-t}$, which still holds since $t\ge10^{28}\ln(1/\rho)$.

Two distinct points therefore have the same projection. Their difference gives signed polynomials $f_k,g_k$ of degrees below $m$ with

~~~math
       F_k(X)\mid f_k(X^k)-Xg_k(X^k),\qquad
                f_k(y)=x_k g_k(y)\ne0 .                              \tag{3}
~~~

The nonzero condition follows because the first members of the pairs are distinct points. It ensures a denominator below can be inverted.

### Saturation with one shared copy of the original positions

Define $Q_k(Y)$ as the monic generator of the ideal of rational polynomials $Q$ such that $F_k(X)\mid Q(X^k)$. It divides $F$, so it is integral and $\deg Q_k<m$. Its roots are precisely the $`k`$th powers of the roots of $F_k$. Indeed use the largest multiplicity among roots over each image, since the power map is unramified away from zero. This prescription is invariant under conjugation.

Take $W$ lists of $2m$ positions. One list carries the powers of $y$. For each $k$ and $1\le i<k$ another list carries these same powers multiplied by $x_k^i$. Different lists may have repeated values. Evaluate the total modulo $p$, and let $M'$ minimize the same lattice cost at threshold $t$ in the resulting kernel, with greatest rank at ties.

Two copies of $N$ in each list give cost at most

~~~math
      2W(Dt+m\sigma)
        \le 2mW\left(\frac{4}{100R}+150\rho\right)
                        <\frac{n}{10}<\ln p .
~~~

Thus $M'$ is saturated in the full integer lattice. Every fitting shift by $0,\ldots,km$ of $M_k$ embeds into $M'$ by interleaving the original list with the $k-1$ lists for $k$. These are isometric embeddings into the kernel, so the variational inclusion applies.

The rational span of these shifts contains **all** multiples of $F_k$ in width $2km$. Indeed $M_k$ uses both endpoints, since otherwise a unit shift into unused space would map it into itself by the same inclusion, contradicting its extreme occupied position. Divide the rows by $F_k$ and reduce modulo a divided row of largest degree $km-1-\deg F_k$. Shifts of the other divided rows span that quotient by coprimality, and the remaining multiple of the largest row needs shifts by at most $km$. This also covers a constant divided row.

In particular $Y^i Q_k(Y)$ for $0\le i\le m$ belongs to the rational span of $M'$ on the **original list alone**, by substituting $Y=X^k$. These shifts for all $k$ span their monic gcd $`Q_*`$ by the same division argument, now at width $2m$. The gcd is integral, so saturation implies $`Q_*(y)=0\bmod p`$.

### The common root

Choose a root $\beta$ of an irreducible factor of $`Q_*`$ vanishing at $y$ modulo $p$. It is a nontorsion unit with degree at most $D$ and log measure at most $H_F$. For each $k$ some root $\alpha_k$ of $F_k$ satisfies $\alpha_k^k=\beta$. By (3),

~~~math
                  \alpha_k=\frac{f_k(\beta)}{g_k(\beta)}
                                 \in\mathbb Q(\beta).
~~~

Indeed $g_k(\beta)$ reduces to the nonzero $g_k(y)$. Thus each $\alpha_k$ is a unit in the same field, and the reduction at $\beta\mapsto y$ extends to all these quotients.

The integers $L/k$ have gcd one. Choose integers $c_k$ with $\sum_k c_k L/k=1$. The unit

~~~math
                    \gamma=\prod_k\alpha_k^{c_k}
                   \quad\text{satisfies}\quad \gamma^L=\beta .
~~~

It generates $\mathbb Q(\beta)$ since it belongs to that field and has $\beta$ as a power. Its log measure is $H(\beta)/L$. Consequently

~~~math
             L H_{D_0}\le H(\beta)\le H_F
                         \le\rho-\frac D{4m}\ln(1/\rho)<\rho.
~~~

This proves (1). Neither the chosen modular roots nor the maximizing translations needed compatibility conditions.

## Realizing all the intersections

For (2), necessity follows from (1). Suppose now that $Lh<\eta$. Choose a least-degree nontorsion unit $\delta$ with $L H(\delta)<\eta$. As in the [fixed-interval construction](the-exact-stride-cutoff-for-one-affine-intersection-at-full-width.md#filling-the-fixed-interval-at-every-stride-below-the-cutoff), every power retains degree. Put

~~~math
       A=\left\lceil\eta/(2L H(\delta))\right\rceil,\qquad
       \gamma=\delta^A,\qquad \beta=\gamma^L,
       \qquad \theta=H(\beta)\in[\eta/2,\eta).
~~~

At arbitrarily large primes admitting a scalar reduction of $\delta$, take $y$ to be the reduction of $\beta$ and take the reductions of $\gamma^{L/k}$ for the individual roots. This realizes the prescribed roots with $u$ the reduction of $\gamma$. The same norm estimate as in the linked proof gives order at least $m$ for $y$ and preserves the binary partition at $\beta$. All the roots belong to $\mathbb Q(\beta)$. The support and embedding estimates give

~~~math
      \ln |B|=m\theta+O(\ln(2m)),\qquad
      \ln|B-x_k\cdot B|\le m\theta+O(\ln(2m)).
~~~

Here the constants can depend on the fixed unit and finite list of strides. The average over occurring differences gives $U_k\ge |B|^2/|B-x_k\cdot B|$ for every $k$, proving (2). The proof applies unchanged at $m=n$ with $\eta/W$ throughout the construction, since $W$ is fixed as the primes grow. Necessity in this case follows by (1) with $R=W$.

## A forced failure at doubly logarithmic stride

The [degree estimate (1)](abelian-subfields-and-the-relations-at-all-later-powers.md#the-height-estimate), even with the rational subfield alone, shows that (1) requires

~~~math
                      L\ll \rho
           \left(\frac{\ln(2m)}{\ln\ln(5m)}\right)^3 .                \tag{4}
~~~

Indeed it applies to $\gamma$ with log measure below one and degree at most $m$. The function in that estimate is eventually decreasing, and bounded degrees only change the absolute constant.

Take $`\mathcal K=\{2,\ldots,K\}`$, so $W=1+K(K-1)/2$. The lcm is at least $2^K/(K+1)$, since every binomial coefficient in row $K$ divides it. For each prime the valuation of a binomial coefficient is a sum of zeros and ones over the prime powers through $K$, by the factorial valuation formula. This proves the divisibility, and the row sums to $2^K$. Hence for every sufficiently large $n$ we may take

~~~math
           K=\left\lceil5\ln\ln n\right\rceil,\qquad
                     m=\lfloor n/W\rfloor .
~~~

For every allowed $y$ with $0<\rho\le10^{-30}$ there is a $k$ between $2$ and $K$ at which **every** $`k`$th root $x$ of $y$ satisfies

~~~math
               \max_z |B\cap(z+x\cdot B)|\le |B|^{2e^{-t}} .          \tag{5}
~~~

Indeed $5\ln2>3$, so (4) would fail otherwise. In particular, at this word length we obtain the positive growth bound

~~~math
        \min_{2\le k\le K} U_k>\sqrt{|B|}
                  \quad\Longrightarrow\quad |B|>\exp(10^{-30}m)
~~~

for every $y$ of order at least $m$. This implication has no small-rate assumption.

At the same $K$, one can instead take $m=n$ and $0<W\rho\le10^{-30}$ in (5). The assertion remains true when one restricts attention to $y$ admitting roots for the whole list. The proof also works just with the largest power of each prime through $K$, since they have the same lcm.

### A uniform version of the remaining question

With $\eta$ fixed, let $a_K$ indicate the existence of an input on the left of (2) for the list $2,\ldots,K$. This is exactly the indicator of $`h\mathop{\mathrm{lcm}}(1,\ldots,K)<\eta`$. Hence $\sum_{K\ge2}a_K z^K$ is either a polynomial or $z^2/(1-z)$. At a cutoff $n\le N$, the corresponding series is always a polynomial, of degree at most $5\ln\ln N+O(1)$ by (4). This last statement applies also at larger $K$ using the monotonicity of the lcm, even though $m$ changes.

It remains to prove that the degree stays bounded independently of $N$. Equivalently, it suffices to replace the growing $K$ in (5) by a fixed integer, at the associated width and in the fixed interval $\eta/3\le\rho\le\eta$. By (2), even the weaker upper bound $|B|^{1/2}$ for one stride on each input would suffice. The [ordinary comparison](a-single-power-and-a-tauberian-bound-for-the-minimum-ordinary-support.md#lifting-the-counts-and-comparing-widths) then gives uniform exponential growth of the original binary sums.

## A uniform Abel estimate for one input at a time

Here one can average the overlaps **before** maximizing over inputs. Let $\Lambda(k)=\ln q$ if $k=q^a$ for a prime $q$ and $a\ge1$, and zero otherwise. Use the test (2) with $2,\ldots,K$, allowing $K$ to vary. For a single input put

~~~math
      b_k=\mathbf 1_{\{U_k^2>|B|\}},\qquad
      A(z)=\sum_{k=2}^K b_k\Lambda(k) z^k,\qquad
      P(z)=\sum_{k\ge2}\Lambda(k)z^k .
~~~

Let $A_N(z)$ be the maximum of $A(z)$ over all such inputs of bit length at most $N$, including the choice of $K$, and zero if none exist. For $0<z<1$ put $A_\infty(z)=\sup_N A_N(z)$. Then

~~~math
 \begin{aligned}
  A_N(z)&\le A_N(1)\le 3\ln\ln N-3\ln\ln\ln N+O(1),
  \\ A_\infty(z)
      &=\sup_{\substack{D\ge1\ \mathrm{integer}\\D=1\ \mathrm{or}\ Dh<\eta}}
                   \sum_{\substack{k\mid D\\k\ge2}}\Lambda(k)z^k .
 \end{aligned}                                                        \tag{6}
~~~

Indeed let $D$ be the lcm of the successful strides, using one for an empty set. All successful prime powers divide $D$, so $A(1)\le\ln D$. Applying (1) and (4) just to the successful strides proves the upper estimates. Their reduced $W$ still has $mW\le n$, and the term $2e^{-t}$ is below $1/2$. Conversely, given $D\ge2$ with $Dh<\eta$, use $K=D$ and the construction in (2) with exponent $D$ in place of $L$. Take the width for the **whole** list $2,\ldots,K$. Every divisor of $D$ above one succeeds simultaneously, since the proof only used $k\mid D$ for each required success and $m\to\infty$. This proves (6).

The denominator $P(z)$ tends to infinity and is at least a constant times $1/(1-z)$ near one. Indeed up to index $J$ the sum of its coefficients is $`\ln\mathop{\mathrm{lcm}}(1,\ldots,J)\ge J\ln2-\ln(J+1)`$. Use $J=\lfloor1/(1-z)\rfloor$. It follows that

~~~math
  \boxed{\displaystyle
      \lim_{z\uparrow1}\lim_{N\to\infty}\frac{A_N(z)}{P(z)}
          =\mathbf 1_{\{h=0\}},\qquad
      \lim_{N\to\infty}\lim_{z\uparrow1}\frac{A_N(z)}{P(z)}=0 .}        \tag{7}
~~~

In fact if $h=0$, taking $D$ divisible by every integer through a growing cutoff gives $A_\infty(z)=P(z)$ at **every** $0<z<1$. For $h>0$ one has $A_\infty(1)\le\ln\max(1,\eta/h)$, interpreting the left side by monotone limits.

Thus an absolute saving at even **one fixed argument** in the first limit suffices. We have the stronger convergence to zero along every diagonal $z=z_N\uparrow1$ satisfying $(1-z_N)\ln\ln N\to0$, by (6). That diagonal estimate does not justify interchanging the limits. This locates the missing uniformity in an average of explicit finite intersection tests.
