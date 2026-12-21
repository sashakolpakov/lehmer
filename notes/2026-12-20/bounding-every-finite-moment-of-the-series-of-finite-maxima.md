# Bounding every finite moment of the series of finite maxima

For an integer $L\ge68$ and each integer $q\ge2$, take primes $p$ of bit length **exactly** $q$. Put $m=Lq$ and use multipliers $x$ of order at least $m$ in $\mathbb F_p^\times$. Write

~~~math
 S_j=\left\{\sum_{i=0}^{j-1} b_i x^i:b_i\in\{0,1\}\right\},
 \qquad A=S_m,\qquad
 c_L(q)=\max_{p,x:\,qA\ne\mathbb F_p}\frac{|A|}{|qA|},
 \qquad C_L(z)=\sum_{q\ge2}c_L(q)z^q .
~~~

Here $qA$ uses $q$ copies of $A$, and the empty maximum is zero. Let $d=d_L$ be the least degree of a nontorsion algebraic unit with log Mahler measure less than $(\ln2)/L$, with $d=\infty$ if there is none.

## A common bound up to the first divergent moment

**Theorem.** For sufficiently large $L$ with $d<\infty$, uniformly at every index,

~~~math
             \boxed{\displaystyle c_L(q)\le (C/q)^d .}               \tag{1}
~~~

All constants are absolute. For $d=\infty$ and sufficiently large $L$, the series is identically zero by the [first coefficient bound](the-first-nonzero-coefficient-and-the-tail-at-one.md#two-scales).

Take $d<\infty$ and let $N$ be any positive integer up to the first nonzero index. In particular, by that same bound we may take

~~~math
 N=\left\lfloor\tfrac12 R_L\ln R_L\right\rfloor,\qquad
 R_L=\min_{Lh(P)<\ln2}\frac{\deg P}{\ln2-Lh(P)}
~~~

for sufficiently large $L$. Here $P$ runs over the minimal polynomials of nontorsion algebraic units and $h(P)=\ln M(P)$. For every integer $0\le k\le d-2$, summing (1) by integral comparison gives

~~~math
 \boxed{\displaystyle
      \sum_{q\ge2}q^k c_L(q)
      \le C^d N^{k+1-d}
                       \left(\frac1N+\frac1{d-k-1}\right).}           \tag{2}
~~~

These are all the finite moments by the [integer exponent theorem](an-integer-decay-exponent-for-repeated-subset-sums-before-coverage.md#two-possible-rates). With the displayed choice of $N$, since $R_L\ge d/\ln2$ and $d\to\infty$ along the finite values as $L\to\infty$, (2) gives

~~~math
         \ln\left(\sum_{q\ge2}q^k c_L(q)\right)
           \le -(d-k-1)(\ln d+\ln\ln d)+O(d)
                  \qquad(0\le k\le d-2).
~~~

There is also a bound depending only on the order. For all $L\ge68$ and integers $k\ge1$,

~~~math
          \boxed{\displaystyle
        d_L>k+1\quad\Longrightarrow\quad
         C_L^{(k)}(1^-)\le\sum_{q\ge2}q^k c_L(q)\le C_1^k .}         \tag{3}
~~~

For large $L$ and finite $d$ use $N=d$ in (2). The bound $2C^d d^{k+1-d}$ is at most $2C^{k+2}$ when $d\ge\max(C,k+2)$ and $C\ge1$. Bounded $d$ gives only bounded $k$, and only finitely many $L$ have bounded finite $d$ by finiteness at bounded degree and measure. For each of the finitely many smaller $L$ with finite $d$, the integer exponent theorem gives finiteness of each relevant moment. For any remaining $L$ with $d=\infty$ the [finite maxima series is a polynomial](an-integer-decay-exponent-for-repeated-subset-sums-before-coverage.md#when-the-series-of-finite-maxima-is-a-polynomial), so its moments are bounded by a fixed exponential in $k$. This proves (3) after enlarging $C_1$.

The proof of (1) uses two choices of lattice. The first gives a polynomial quotient in which an entire body of integral points can be read. The second uses the geometry of that body to measure the loss from reduction modulo $p$.

## Integral points from the first minimization

Assume $L$ is sufficiently large and fix an eligible input with $qA$ proper. Put $g=\ln(|qA|/|A|)$. We can assume $g\le d\ln q$, since otherwise (1) already holds. We recall the [first minimization and estimate (4)](the-first-nonzero-coefficient-and-the-tail-at-one.md#a-bound-on-the-ratio-from-the-last-equal-pair). Here $q$ tends to infinity uniformly as $L$ grows, $L\ll(\ln q)^3$ and $q\ge256\ln(8m)$. At threshold

~~~math
                   \lambda=\ln\frac{q+1}{128\ln(8m)}
~~~

there is a width $w$ with $m-w\le D$ and a monic integral polynomial $F$ of degree $D$ with unit constant term, $F(x)=0\bmod p$ and $\ln M(F)<(\ln p)/m$. Every irreducible factor of $F$ vanishing at $x$ is nontorsion by the [cycle argument at the equal pair](an-exact-finite-list-for-adding-positions-instead-of-repeating-the-set.md#full-coverage-with-a-logarithmic-number-of-copies). The estimate on $g$ gives

~~~math
          g\ge D\big(\tfrac12\ln q+\tfrac12\ln D-C_2\ln\ln q\big)
                       \ge\tfrac13 D\ln q,\qquad d\le D\le3d .        \tag{4}
~~~

Also $D\le q\ln2/\lambda$, so $w-D\ge D$.

Write $\mathcal O=\mathbb Z[X]/(F)$, $E=\mathcal O\otimes_{\mathbb Z}\mathbb R$, and let $I\subset\mathcal O$ be the kernel of evaluation modulo $p$ at $x$, of index $p$. For $j\ge D$, let $R_j:\mathbb R^j\to E$ take coefficient vectors to remainders, and put $Z_j=R_j[-1,1]^j$. The minimizing lattice at $w$ is $\ker R_w\cap\mathbb Z^w$, with basis the fitting shifts of $F$. Its orthogonal quotients of rank $r$ have determinant at most $e^{r\lambda}$ by comparison with their kernels.

The [translate estimate in the first space](../2026-12-19/a-logarithmic-digit-alphabet-for-the-exact-finite-support-bound.md#hitting-every-class-in-the-first-space) with $u=e^\lambda$ therefore gives a representative of sup norm at most $4e^\lambda\ln(8w)\le(q+1)/32$ in every translate of this lattice in $\ker R_w$. Indeed the estimate uses only weak stability of the dual scaled by $u$, which follows by dualizing the quotient bounds.

If $z\in\mathcal O\cap(q/4)Z_w$, its real representative of sup norm at most $q/4$ differs from any integral representative by an element of $\ker R_w$. Using the translate estimate gives an integral representative with digits bounded in magnitude by $\lfloor q/2\rfloor$. Shifting every digit by $\lfloor q/2\rfloor$ gives

~~~math
          (\mathcal O\cap(q/4)Z_w)\bmod I
                   \ \subseteq\ \text{one translate of }qA.           \tag{5}
~~~

## A second minimization in the remainder space

At each integer width $w-D\le j\le w$ put the [Lewis metric](../2026-12-19/lifting-masks-at-the-actual-log-support.md#a-metric-for-the-entire-word) on $E$ for the columns $X^i\bmod F$, $0\le i<j$. The columns are nonzero and span $E$. In orthonormal coordinates write them as $\omega_i u_i$ with

~~~math
          \|u_i\|=1,\qquad \sum_{i\lt j}\omega_i u_i u_i^{\mathsf T}=I_D,
                      \qquad \sum_{i\lt j}\omega_i=D,\qquad
                     0<\omega_i\le1 .                                 \tag{6}
~~~

The identity and multiplication by $X$ are contractions from width $j$ to width $j+1$ by the metric comparison (6) there. They preserve $I$ since $X$ is a unit and $x\ne0$. In this metric $Z_j$ lies in the ball of radius $\sqrt D$ by Cauchy–Schwarz, and contains the Euclidean unit ball by (6).

Put $t=q/64$, so $t>1$ for sufficiently large $L$. At each width take a greatest-rank minimizer $M$ over sublattices of $I$ for

~~~math
             \ln\det M+(D-\mathop{\mathrm{rank}}M)\ln t .
~~~

All volumes and determinants at this width use the indicated metric, with covolumes in the respective spans. Write $`V=\mathop{\mathrm{span}}M`$, $W=V^\perp$, $\pi$ for orthogonal projection onto $W$, $J=\pi I$, and $s=\dim W$. Call a lattice weakly stable if every sublattice has determinant at least one. Then

~~~math
              M=I\cap V,\qquad t M^\vee\ \text{and}\ J/t
                               \ \text{are weakly stable}.             \tag{7}
~~~

The dual is taken in $V$. Saturation follows by optimality. Every orthogonal quotient of $M$ of rank $r$ has determinant at most $t^r$ by comparison with its kernel. Dualizing gives the first stability condition. Lifting any positive rank-$`r`$ sublattice of $J$ and adjoining $M$ shows that the projected sublattice has determinant strictly greater than $t^r$, by optimality and the rank convention. These are the [variational determinant inequalities](../2026-12-18/exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md#the-minimizing-spans).

The minimizing spaces are nested under both contractions. In fact if the image of the first minimizer projects with positive rank $r$ off the second minimizing space, the projection factors through a rank-$`r`$ orthogonal quotient of the first minimizer followed by a contraction. This contradicts the strict lower bound at the second width. The projected group is a lattice since it is contained in the projection of $I$ off the span of a sublattice of $I$.

## Covering every central section at a constant scale

We show that every class of $V/M$ has a representative in $6t Z_j\cap V$. The assertion is immediate if $V=0$. For $V\ne0$ let $Y$ be a standard Gaussian vector in $E$ and set

~~~math
       a_i=\langle Y,u_i\rangle,\qquad
       Z=\sum_i \omega_i u_i\tanh(a_i/3),\qquad
       B=\sum_i\omega_i u_i u_i^{\mathsf T}\mathop{\mathrm{sech}}^2(a_i/3).
~~~

The random point $Z$ lies in $Z_j$ and has mean zero, an interior point. Its derivative in $Y$ is $B/3$. Gaussian integration by parts gives, for every smooth $f$ and every $v\in E$,

~~~math
          \mathbb E\langle Bv,\nabla f(Z)\rangle
                        =\mathbb E[f(Z)\langle v,3Y\rangle].
~~~

The matrix with columns $\sqrt{\omega_i}u_i$ has orthonormal rows. Applying this contraction to the coefficients $\sqrt{\omega_i}\langle v,u_i\rangle\tanh^2(a_i/3)$ and using the fourth moment of each $a_i$ gives

~~~math
     \mathbb E\|(I_D-B)v\|^2
        \le\sum_i\omega_i\langle v,u_i\rangle^2
                        \mathbb E\tanh^4(a_i/3)
        \le \tfrac1{27}\|v\|^2 .
~~~

Also $`\mathbb E\langle v,3Y\rangle^2=9\|v\|^2`$. These are the hypotheses of [Letwin, Reis and Rothvoss, Lemma 4.3](https://hexagonmath.org/pdf/2612.01564v1#page=13) with their full differentiation space equal to $E$, their section equal to $V$, and $r=1/3$, $b=3$. The lemma bounds the covering radius of $M/t$ in $Z_j\cap V$ by

~~~math
          \frac{3}{(1-1/3)^{3/2}\tau((M/t)^\vee)}
                  \le 3(3/2)^{3/2}<6 .
~~~

Here $\tau$ is the infimum of determinant to the reciprocal rank over positive-rank sublattices, and (7) gives $\tau((M/t)^\vee)\ge1$. This proves the asserted covering after scaling back.

In particular $s=0$ is impossible. Otherwise every class of $E/I$ would meet $6t Z_j$, and every integral class would have an integral representative there. Since $6t Z_j\subset(q/4)Z_w$, this would contradict (5) and properness.

## How much volume survives modulo the ideal

We first bound the volume on the complementary section $Z_j\cap W$. In our metric $`\mathop{\mathrm{vol}}_D Z_j\ge 2^D`$. Indeed write $b_i=\omega_i u_i$ and $b_K$ for the matrix of the columns indexed by a set $K$ of size $D$. By the [zonotope formula](../2026-12-19/lifting-masks-at-the-actual-log-support.md#a-metric-for-the-entire-word), Hadamard and Cauchy–Binet applied to (6),

~~~math
         2^{-D}\mathop{\mathrm{vol}}_D Z_j
             =\sum_K|\det b_K|
             \ge\sum_K\frac{(\det b_K)^2}{\prod_{i\in K}\omega_i}
             =1 .
~~~

Projection onto $V$ has volume at most $\exp(O(D))$ since $Z_j$ lies in a ball of radius $\sqrt D$. Here and below the volume of a ball of this radius in any dimension $1\le r\le D$ is at most $(C_3\sqrt{D/r})^r$, and we use volume one in dimension zero. Integrating the parallel sections shows that one translate of $W$ cuts out volume at least $\exp(-O(D))$. Subtract a point of this section and divide by two. By symmetry and convexity its image is in $Z_j\cap W$, giving

~~~math
                   \mathop{\mathrm{vol}}_s(Z_j\cap W)\ge \exp(-O(D)).
~~~

Each class modulo $J$ meets $t Z_j\cap W$ in at most $\exp(O(D))$ points. Indeed subtract one of the points and divide by $t$. The differences belong to $J/t$ and have length at most $2\sqrt D$. Since $J/t$ is weakly stable, [Letwin, Reis and Rothvoss, Corollary 4.4, equation (4.6)](https://arxiv.org/pdf/2610.29238#page=19) gives at scale one

~~~math
 \#\{z\in J/t:\|z\|\le2\sqrt D\}
      \le e^{4\pi D}\sum_{z\in J/t}e^{-\pi\|z\|^2}
      \le e^{4\pi D}(1-e^{-1/(2\mathrm e)})^{-s}.
~~~

For $s=1$ the required bound follows directly by spacing at least one. Thus the image of $t Z_j\cap W$ in $W/J$ has volume at least $t^s\exp(-O(D))$.

Above each class in this image the full fiber of $E/I\to W/J$ is represented in $7t Z_j$ by adding representatives from $6t Z_j\cap V$. The fiber volume is $\det M$, as seen by first reducing in $W$ by a lift from $J$ and then in $V$ by $M$. Consequently

~~~math
             \mathop{\mathrm{vol}}(7t Z_j\bmod I)
                         \ge\det M\,t^s\exp(-O(D)).
~~~

Every point of $7t Z_j$ rounds in the first $D$ powers to a point of $\mathcal O\cap(q/4)Z_w$, since the rounding error lies in $Z_j/2$ and $7t+1/2\le q/4$. The power-basis cells modulo $I$ have volume $\det\mathcal O$ each. Hence (5) gives

~~~math
               \ln |qA|\ge
                 \ln\frac{\det M}{\det\mathcal O}+s\ln q-O(D).         \tag{8}
~~~

## Recovering the full degree in the exponent

At the $D+1$ widths the positive codimensions are nonincreasing and at most $D$. Some consecutive pair has equal codimension $s$. At the first width $j$ of this pair the space $V$ is invariant under multiplication by $X$, since the identity and this multiplication both take $V$ into the next space of equal dimension.

The rational span of $M$ is therefore an ideal of $\mathbb Q[X]/(F)$. It is generated by a monic divisor $G$ of $F$ with $\deg G=s$, integral by Gauss's lemma. This includes $G=F$ if $M=0$. Put $M_0=\mathcal O\cap V$. Then $M_0$ is the kernel in $\mathcal O$ of taking remainders modulo $G$, since division by monic $G$ preserves integral coefficients. In particular the projections of the first $s$ powers are a lattice basis of $\pi\mathcal O$, with

~~~math
              \det(\pi\mathcal O)=\frac{\det\mathcal O}{\det M_0}
                               \le 1
~~~

by the column length bounds. If $G(x)\ne0\bmod p$, then $M_0$ maps onto $\mathbb F_p$ under evaluation and $[M_0:M]=p$ by (7). This gives $\det M\ge p\det\mathcal O=\det I$, impossible since optimality against the full lattice gives $t^s\det M\le\det I$ with $s>0$ and $t>1$. Thus $G(x)=0\bmod p$ and $M=M_0$. An irreducible factor of $G$ vanishing at $x$ has degree at least $d$ by the properties of $F$, proving $s\ge d$.

Distinct modular readings in $S_j$ give distinct projected points of $\pi\mathcal O$ by $M_0\subseteq I$. Choose one word per reading. The points and the translates of their fundamental half-open cells in the first $s$ projected powers all lie in the ball of radius $2\sqrt D$ in $W$ by the bound on $Z_j$. Since $m-j\le2D$, we obtain

~~~math
       \ln|A|\le (m-j)\ln2+\ln|S_j|
           \le 2D\ln2+\ln\frac{\det M}{\det\mathcal O}
                           +s\ln(C_4\sqrt{D/s})
           \le\ln\frac{\det M}{\det\mathcal O}+O(D).
~~~

Subtract this from (8). Using $d\le s\le D\le3d$ gives

~~~math
             g\ge s\ln q-O(D)\ge d(\ln q-O(1)).
~~~

This proves (1). The exponential bound (3) controls every moment below the first divergent one. It leaves open whether one fixed $L$ has no divergent moment.
