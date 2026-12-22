# The integer part of the last constant nullity length

A short prefix lets us identify **every integer threshold** for the first decrease in binary nullity. With a suitable choice of prefix, the integer parts can change only at prescribed bit lengths. This gives two tests for uniform exponential growth. One is a radial derivative estimate at one angle. The other only asks for a bounded real projection of an Abel average on a positive proportion of angles along a subsequence. We give quantitative bounds for both. The required regularity remains open.

## The finite statistic

At an $n$-bit prime $p$ take $x$ of order at least $n$ and let $`R_m`$ be the nullity over $`\mathbb F_p`$ of the matrix with rows

~~~math
         c\in\{-1,0,1\}^m,\qquad \sum_{i=0}^{m-1}c_ix^i=0\pmod p .
~~~

For an integer prefix $u$ keep the inputs with $`R_u<u`$. The nullity is then nonincreasing from $u$ on, by shifting a nonzero relation to end at each new site. Define

~~~math
 T(p,x)=\max\{m\ge u:R_m=R_u\},\qquad
 T_n=\max_{p,x}T(p,x),\qquad
 b_n=\max\{300,\lfloor T_n/n\rfloor\}.
~~~

Here the second maximum runs over kept inputs and is zero for the empty set. Use $`b_n=300`$ at any omitted initial indices. We work at sufficiently large $n$, where finiteness follows from the [first drop theorem (2) and (4)](the-first-drop-of-binary-rank-in-one-prime-cycle.md#exact-transfer-until-the-rank-decreases). One may impose the stronger order restriction $`\mathop{\mathrm{ord}}_p(x)>p^{1/3}`$ throughout.

For a nontorsion algebraic unit $\beta$ let $P$ be its monic minimal polynomial, $d=\deg P$ and $H=\ln M(P)$. Let $`R_u^{\rm nat}(P)`$ be the rational nullity for the signed rows of length $u$ vanishing at $\beta$. Define the integer

~~~math
 C(u)=\max\left(\{300\}\cup\left\{\left\lfloor\frac{\ln2}{H}\right\rfloor:
      d\lt u,\quad H<\frac{\ln2}{300},\quad R_u^{\rm nat}(P)=d\right\}\right).
~~~

All such polynomials have coefficient magnitudes at most $2^d e^H$, so this is a finite maximum. Once $`R_u^{\rm nat}(P)=d<u`$, this equality persists at every larger width. Indeed the span consists of all fitting multiples of $P$ by dimension, and padding and shifting preserve this property. Thus $C(u)$ is nondecreasing. The [degree estimate (3)](the-second-term-in-the-fourth-root-bound.md), with finiteness at bounded degree and bounded measure, gives

~~~math
            C(u)\ll (\ln u/\ln\ln u)^3\qquad(u\to\infty).
~~~

**Theorem.** For every fixed $A$ and integer prefix $u=u(n)\to\infty$ satisfying the indicated upper bound, we have

~~~math
  \boxed{\displaystyle
       u\le 2\log_3\log_2 n + A
                  \quad\Longrightarrow\quad b_n=C(u)
           \quad\text{for all sufficiently large }n.}                \tag{1}
~~~

In particular $`\lfloor\log_2\log_2 n\rfloor`$ plus any fixed integer is allowed. By the [first drop limit (1)](the-first-drop-of-binary-rank-in-one-prime-cycle.md#two-ranks-to-compare) and its [prefix extension](the-first-drop-of-binary-rank-in-one-prime-cycle.md#duration-and-the-abel-limit), $`b_n`$ is bounded exactly when the ordinary binary subset sums have uniform exponential growth. Equivalently, the infimum $h$ of the positive log measures of algebraic units is positive.

## Proof of the integer equality

Suppose $T=T(p,x)\ge300n$. By [exact transfer (4) and the volume bound (5)](the-first-drop-of-binary-rank-in-one-prime-cycle.md#duration-and-the-abel-limit), some $P$ as above satisfies

~~~math
         d\le R_u\lt u,\quad P(x)=0\pmod p,\quad TH\le\ln p\lt n\ln2 ,
~~~

and the binary partitions at $x$ and $\beta$ agree through $T$. In particular $`H<(\ln2)/300<1/400`$. The [binary rank theorem (6)](a-uniform-width-for-the-rank-of-the-binary-relations.md#a-smaller-width-for-rank) at width $n$ applies since $\sqrt d\ln(2d)=o(\ln n)$. Thus $`R_u=R_n=d`$. The rational nullity at $u$ is at least $d$ by divisibility by $P$, and at most $`R_u`$ by reduction of minors of the identical signed row list. This proves $`b_n\le C(u)`$.

For the reverse inequality let $P$ enter the maximum, and put $M=M(P)$ and $k=\lfloor(\ln2)/H\rfloor$. The issue is how close $M^k$ can be to $2$. The polynomial is reciprocal by [Smyth's bound as used in the reversal test](the-first-drop-of-binary-rank-in-one-prime-cycle.md#one-pair-of-binary-words-separated-by-reversal). Write $d=2l$. There are $l$ inverse pairs since $\pm1$ are excluded. Up to a sign, $M$ is the product of the $e$ roots of modulus greater than one, with at most one from each pair. It is an algebraic unit. Conjugating preserves the pairing, so each conjugate has modulus at most $M$ and

~~~math
        D=[\mathbb Q(M):\mathbb Q]
          \le \binom{l}{e}2^e\ll 3^l/\sqrt l .
~~~

Indeed the largest term occurs at $e=2l/3+O(1)$ by the ratio of successive terms, and the estimate follows by Stirling's formula. Hence $D=o(\ln n)$ uniformly in the range of (1), using $`d<u`$ and the increasing bound $3^{d/2}/\sqrt d$.

Since $2$ is not a unit, $`M^k<2`$. Take the absolute norm of $2-M^k$ in $\mathbb Q(M)$, bounding every other factor by four. We get

~~~math
     \ln2-kH\ge\frac{2-M^k}{2}\ge\tfrac12 4^{1-D},
     \qquad n(\ln2-kH)\ge n^{1-o(1)}.                               \tag{2}
~~~

This exceeds $d\ln(kn)+\ln2$ for all sufficiently large $n$ by the degree estimate above.

There exists an $n$-bit prime and a reduction $\beta\mapsto x$ of order greater than $p^{1/3}$. Indeed the [moving-field prime ideal count](linear-binary-averages-at-a-degree-record.md#determinants-and-reductions-at-this-width) uses $`\ln |D_K|+d\ln d=o(n)`$ for $K=\mathbb Q(\beta)$, where $`D_K`$ is the field discriminant. This holds uniformly by $`\ln |D_K|\le d\ln d+2dH`$. The same count discards primes of small reduction order by bounding the product of the norms of $\beta^i-1$ through $i\le 2^{n/3}$, with log cost $O(d2^{n/3}+H2^{2n/3})$.

At any such reduction every signed relation through width $kn$ lifts to $\beta$. A nonzero evaluation would have absolute norm at most

~~~math
                (kn)^d e^{knH}<2^{n-1}\lt p
~~~

by (2), yet its norm would be divisible by $p$. At $u$ a nonzero rational rank minor of size $u-d$ has magnitude at most $`u^{u/2}<p`$. Thus the modular row span there consists of all fitting multiples of the reduction of $P$. Padding and shifting through $kn$ give the same conclusion at each intermediate length, since all relations still lift. Hence $T(p,x)\ge kn$. This proves (1) with either order restriction.

## Radial samples and integer jumps

Take any fixed integer $A$ and set

~~~math
   N_j=2^{L_j},\qquad
   u(n)=A+j\quad(N_j\le n\lt N_{j+1}),
   \qquad L_j=\lceil 3^{j/2}\rceil\quad\text{or}\quad L_j=2^j .
~~~

Both choices satisfy (1) and $`N_{j+1}\ge N_j^{3/2}`$ for large $j$. Put $`c_j=C(A+j)`$ and $`D_j=c_j-c_{j-1}`$. Thus $`b_n=c_j`$ on each sufficiently late interval. Uniform growth gives eventual constancy. Failure gives infinitely many integer jumps $`D_j\ge1`$.

Let $f$ be nondecreasing on the integers $a\ge300$, with $f(300)=0$ and $0\le f(a+1)-f(a)\le1$. Define the Abel average

~~~math
      B_f(z)=(1-z)\sum_{n\ge1} f(b_n)z^n
       =P_f(z)+\sum_{j\ge j_0} w_j z^{N_j},\qquad
      w_j=f(c_j)-f(c_{j-1}) .                                        \tag{3}
~~~

Here $`P_f`$ is a polynomial accounting for an initial segment, and $`w_j\le D_j\ll (\ln j)^3`$. The second identity is exact by taking first differences. In the growth case all these averages are polynomials.

Set $`r_j=e^{-1/N_j}`$ and $`s_j=e^{-1/N_j^{5/4}}`$. Uniformly on $`|\zeta|=1`$,

~~~math
 \begin{aligned}
 B_f(s_j\zeta)-B_f(s_{j-1}\zeta)&= w_j\zeta^{N_j}+O(N_j^{-1/10}),
 \\ (1-r_j)\zeta B_f'(r_j\zeta)&= e^{-1}w_j\zeta^{N_j}+O(N_j^{-1/10}).
 \end{aligned}                                                       \tag{4}
~~~

Indeed at $`s_j`$ the sum through $j$ differs from its boundary value by $`O((1+c_j)N_j^{-1/4})`$, and the later terms are exponentially small in $`N_j^{1/4}`$. For the difference in (4), use the same bound at $`s_{j-1}`$ and $`N_{j-1}\ge N_j^{1/2}`$ for large $j$. For the derivative at $`r_j`$ the earlier terms cost $`O((1+c_{j-1})N_{j-1}/N_j)`$ and the later terms are again exponentially small. The single surviving factor is $`(1-r_j)N_j r_j^{N_j-1}=e^{-1}+O(1/N_j)`$.

In particular let $f(a)=a-300$. Uniform growth follows if

~~~math
     \limsup_{j\to\infty}(1-r_j)\min_{|\zeta|=1}
                     |B_f'(r_j\zeta)|<1/e .                         \tag{5}
~~~

It also follows from existence of a finite radial limit of $`B_f`$ at **one** point of the unit circle. Under failure the first line of (4) gives jumps of magnitude at least $1-o(1)$ at infinitely many scales simultaneously at every point. At a root of unity of order a power of two the real part even tends to $+\infty$, by eventual positivity of the terms on this radius and divergence of $`\sum w_j`$.

## A square sum at one angle with compressed coefficients

Let $f(a)=\sqrt a-\sqrt{300}$. For any choice of points $`|\zeta_j|=1`$ the second identity in (4) gives

~~~math
 \begin{aligned}
 \sum_{j=j_0}^J (1-r_j)^2|B_f'(r_j\zeta_j)|^2
   &= e^{-2}\sum_{j=j_0}^J w_j^2+O(1)
   \\ &\ge \frac1{4e^2}\sum_{a=c_{j_0-1}+1}^{c_J}\frac1a-O(1).
 \end{aligned}                                                       \tag{6}
~~~

The errors are summable even after multiplication by $`1+c_j`$. For the inequality, split each jump at all intervening integers. Squaring a sum of nonnegative terms gives at least the sum of the squares, and $(\sqrt a-\sqrt{a-1})^2\ge1/(4a)$. Thus finiteness of this series along **any one** choice of angles suffices, and follows in turn from growth. The same conclusion holds for the squared radial differences in (4).

More generally, the square sum in (6) tests growth whenever $`\sum_{a>300}(f(a)-f(a-1))^2=\infty`$. For instance one can take

~~~math
              f(b)=\sum_{300\lt a\le b}\frac1{\sqrt{a\ln a\ln\ln a}}.
~~~

The lower bound in (6) then uses the partial sums of $1/(a\ln a\ln\ln a)$ with factor $e^{-2}$.

One can even take $f(b)$ to count the entries of any fixed strictly increasing infinite sequence of integers above $300$ that are at most $b$. In this case $`w_j^2\ge w_j`$, so the lower bound is $`e^{-2}f(c_J)-O(1)`$ and the single derivative test (5) still works. The chosen thresholds can be arbitrarily far apart.

## A bounded projection on a fraction of the circle

For any of these choices with divergent sum of squared increments, growth is also equivalent to the following condition on values, without derivatives. For some fixed $`M<\infty`$, along some radii $r\uparrow1$ a positive proportion of angles $\theta$ satisfy

~~~math
          |\mathop{\mathrm{Re}}(\omega B_f(re^{2\pi i\theta}))-a|\le M .
                                                                         \tag{7}
~~~

The real center $a$ and the unit complex number $\omega$ may vary with $r$. Only the positive lower bound for the proportion and the width $2M$ need be fixed.

Here is the quantitative bound with $\theta$ uniform on $[0,1)$ and $`V(r)=\sum_{j\ge j_0}w_j^2 r^{2N_j}`$. For a fixed $C\ge1$ independent of $r,a,\omega,M$,

~~~math
  \mathbb P\bigl(\text{event in (7)}\bigr)
        \ll \min\{1,(M+C)^{1/2} V(r)^{-1/4}\} .                     \tag{8}
~~~

Use the trivial bound when $V(r)=0$. Under failure, $V(r)\to\infty$ by (6) and monotone convergence, whereas under growth $`B_f`$ is a polynomial. In particular for the square root choice at $`s_J`$ the bound is $`O_M((\ln c_J)^{-1/4})`$ as $`c_J\to\infty`$, because $`s_J^{2N_J}\to1`$.

To prove (8), use the binary expansion of $\theta$. For each $j$ take the digits in positions $`L_j+1`$ through $`L_{j+1}`$ as the initial digits of a uniform random variable $`U_j`$, appending an independent fresh random tail to each block. The $`U_j`$ are independent since the original blocks are disjoint. Also

~~~math
   |e^{2\pi iN_j\theta}-e^{2\pi iU_j}|\le 2\pi N_j/N_{j+1}.
~~~

The sum of these errors weighted by $`w_j`$ is finite. Absorb it and the bounded polynomial into $C$. It suffices to bound concentration on intervals of half length $R=M+C$ for the sum of independent variables $`w_j r^{N_j}\cos(2\pi U_j)`$, using rotation invariance to absorb $\omega$.

The characteristic function $`\psi(t)=\int_0^1 e^{it\cos(2\pi u)}\,du`$ satisfies

~~~math
                   |\psi(t)|\le(1+c t^2)^{-1/4}
~~~

for an absolute $c>0$. Near zero use $\psi(t)=1-t^2/4+O(t^4)$, and on compact intervals avoiding zero use strict inequality in the triangle inequality. For $`|t|\ge2`$ remove arcs of length $`O(|t|^{-1/2})`$ about $0$ and $\pi$ in the angular variable. On the remaining arcs integration by parts gives $`O(|t|^{-1/2})`$ as the boundary values and total variation of $1/\sin$ there are $`O(|t|^{1/2})`$. These estimates give the displayed bound by decreasing $c$.

The characteristic function of the sum is therefore bounded in modulus by $(1+cV(r)t^2)^{-1/4}$, by multiplying the factors. Majorize the indicator of $`|y-a|\le R`$ by $e^{1/2}\exp(-(y-a)^2/(2R^2))$. Gaussian Fourier inversion bounds its expectation by

~~~math
      O\left(R\int_{\mathbb R} e^{-R^2t^2/2}
                    (1+cV(r)t^2)^{-1/4}\,dt\right)
           \ll R^{1/2} V(r)^{-1/4}.
~~~

This proves (8). The integer separation in (2) is essential to this argument. It gives an exact sequence of nonnegative jumps even at the scales where the ratio of the duration to the bit length lies very close to an integer.
