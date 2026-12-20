# The first block and an Abel test for the excess of unused marks

A finite count can give a quantitative lower bound even when it lands **exactly** on its comparison value. The bound depends on the block length and degree. We get the same conclusion from a signed Abel average. The mechanism is an auxiliary log-convex sequence with a known initial segment.

## Two tests with ordinary subsets

Fix a nontorsion algebraic unit $\beta$ of degree $d$ and $0\lt H=\ln M(\beta)\lt\ln2$. On the first $n$ powers, starting at one, retain each position independently with probability $z/2$. For three independent copies write

~~~math
 A_n(z)=e^{2nH}\Pr(\text{all three sums agree}),\qquad
 D_*(z)=\lim_{n\to\infty}\frac{\ln A_n(z)}{2n}.
~~~

Write $B(u)$ for the limiting probability of three unused marks given agreement when each side instead offers $\lceil un\rceil$ sites without replacement and keeps each offered site independently with probability $1/2$. The [long-width theorem](the-long-width-excess-of-unused-marks-at-a-fixed-unit.md#the-limiting-probability) proves existence of these limits. It also shows that $B(z)>1/8$ at sufficiently small $z$ if and only if some $A_n(z)>1$.

Fix a sufficiently small $0\lt z\lt1$, and put

~~~math
        t=\frac{3z(2-z)}8,\qquad u=1-e^{-t},\qquad
        b=-\ln\int_0^1 e^{-t(1-\cos(2\pi y))}\,dy .
~~~

Then $b\asymp u\asymp z$ with absolute constants. Suppose $H\le b/2$. Use either of the following hypotheses with a real $m\ge1$.

* At some integer $1\le n\le m$ we have $A_n(z)\ge1$.
* At $r=1-1/m$ the Abel average satisfies

~~~math
              (1-r)^2\sum_{n\ge1}r^{n-1}\ln A_n(z)\ge0 .              \tag{1}
~~~

At $m=1$ take only the first term. In either case

~~~math
 \boxed{\begin{aligned}
        D_*(u)&\gg z\,d/m ,
     \\ B(u)-\frac18&\gg
         \frac{z\,d/m}{z+H\ln(e+Hm/(zd))}.
 \end{aligned}}                                                       \tag{2}
~~~

All implied constants are absolute. The density changes from $z$ to $u$ in the lower bounds. There is no dependence on how far above zero the log count or Abel average lies. The bounds allow any number of conjugates on the unit circle.

## The comparison and its initial segment

Use Haar probability on the characters of $\mathbb Z[\beta]$, a torus of dimension $d$. Set $c_i(\chi)=\Re\chi(\beta^i)$ and

~~~math
       Z_n(t)=\int\exp\left(-t\sum_{i=0}^{n-1}(1-c_i)\right)d\chi,
       \qquad W_n=e^{nH}Z_n(t).
~~~

For every $n$,

~~~math
                    A_n(z)\le W_n^2\le A_n(u).                        \tag{3}
~~~

In fact write $Q_z$ for the law of one sum. Then

~~~math
         |\widehat Q_z|^2
             =\prod_i\big(1-\tfrac12 z(2-z)(1-c_i)\big).
~~~

Thus $\int|\widehat Q_z|^{3/2}\le Z_n(t)$. By the [three-factor Fourier argument](the-information-in-a-prefix-of-an-agreeing-triple.md#averaging-the-deleted-population-on-the-fourier-side), $\sum Q_z^3\le(\int|\widehat Q_z|^{3/2})^2$. Conversely the chord of $e^{-tv}$ on $[0,2]$ gives $e^{-tv}\le1-u(2-u)v/2$. Hence $Z_n(t)\le\sum Q_u^2\le(\sum Q_u^3)^{1/2}$ by Parseval and Cauchy–Schwarz.

The increments of $\ln W_n$ are nondecreasing. For clarity, the [cosine covariance argument](../2026-12-09/a-monotone-resolvent-test-for-the-last-power-in-the-prime-cycle.md) works as follows. Under density proportional to $\exp(\sum_i t_i c_i)$ for finitely many $t_i\ge0$, every covariance of two $c_i$ is nonnegative. Use two copies in the covariance identity, writing the two original Haar arguments as $a+b'$ and $a-b'$ in additive notation with independent Haar $a,b'$. The new pair has product Haar law since the map is a surjective torus homomorphism. The product of tilted densities is proportional to

~~~math
                       \exp\left(2\sum_i t_i c_i(a)c_i(b')\right).
~~~

Each cosine difference is minus twice a product of the corresponding sines at $a,b'$. Expanding the exponential in the integral of two differences therefore gives a convergent sum of nonnegatively weighted squares. Integrate this mixed log-partition derivative in the two endpoint weights from zero to $t$, keeping all interior weights equal to $t$. The two intervals with one end removed have identical integrals by the unit action. Hence $W_n W_{n-2}\ge W_{n-1}^2$ for $n\ge2$, taking $W_0=1$.

The increments are bounded above by $H$ and hence converge to $D_t=\lim_n n^{-1}\ln W_n$. By (3) and the embedding bound on the number of binary sums,

~~~math
               0\le D_*(z)\le D_t\le D_*(u)\le H .
~~~

The first $d$ phases are independent uniform turns. Thus the first $d$ increments are exactly $H-b$ and

~~~math
   \tfrac12\ln A_n(z)\le\ln W_n
             \le nD_t-(D_t+b-H)\min(n,d).                             \tag{4}
~~~

A nonnegative log count forces $n>d$ and $D_t\ge(b-H)d/(n-d)$. For a geometric random variable $N$ on the positive integers with mean $m$ we have $\mathbb E\min(N,d)=m(1-r^d)$. Thus (1) forces $m>1$ and $D_t\ge(b-H)(r^{-d}-1)\ge(b-H)d/m$. In fact $m>d$, since $D_t\le H\le b-H$ implies $r^d\ge1/2$. This proves the first part of (2). The second follows by [the deficit-to-mark estimate (12)](the-long-width-excess-of-unused-marks-at-a-fixed-unit.md#finite-blocks-and-a-quantitative-abel-limit) with a sufficiently small absolute multiple of $zd/m$ as its input.

## The additional cost of roots close to the circle

Keep $z$ fixed and take $H$ sufficiently small depending on $z$. For each conjugate $\alpha$ write $a_\alpha=|\ln|\alpha||$, counting both members of a complex pair. Define

~~~math
 \begin{aligned}
    \epsilon&=H-\Phi_{8t}(H)\ll_z\sqrt H\,e^{-t/H},
    \\ G&=d+\sum_\alpha\ln\left(1+\min\left(e^{t/H},
                                     \frac1{d a_\alpha}\right)\right),
 \end{aligned}
~~~

using infinity at $a_\alpha=0$. Here $\Phi$ and the bound on $\epsilon$ are from the [truncated Gaussian estimate (3)](a-truncated-gaussian-bound-for-each-new-phase-and-ordinary-binary-atoms.md#how-much-the-truncation-costs). We claim that **either** test above forces

~~~math
       \boxed{\displaystyle
        \epsilon\ge D_t\gg_z G/m,\qquad
        m\gg_z G\,H^{-1/2}e^{t/H}.}                                  \tag{5}
~~~

In particular $G\gg_z d\ln(1/H)+k/H$ with $k$ the number of neutral conjugates. Indeed $\sum_\alpha a_\alpha=2H$, so at least half the roots have $a_\alpha\le4H/d$. Every neutral root supplies at least $t/H$. For Salem units of degree at least four this gives $m\gg_z d H^{-3/2}e^{t/H}$. The first inequality of (5) can also be used in (2), replacing $zd/m$ by a sufficiently small $z$-dependent multiple of $G/m$.

For the proof let $r_i$ be the successive log volume increments for the powers, indexed starting at $i=1$, with $r_i=\infty$ through $i=d$. For $i>d$ this is the log minimum coefficient norm of a degree $i-1$ monic multiple of the minimal polynomial over the reals. In particular $r_i\ge H$. By $`1-\cos(2\pi y)\ge8\|y\|^2`$ with distance to the nearest integer, the [successive Gaussian comparisons](a-truncated-gaussian-bound-for-each-new-phase-and-ordinary-binary-atoms.md#ordinary-powers-and-their-largest-fiber) give

~~~math
             \ln W_n\le n\epsilon-
                 \sum_{i=1}^n(\Phi_{8t}(r_i)-\Phi_{8t}(H)).            \tag{6}
~~~

In particular $D_t\le\epsilon$. We prove for $i>d$ the additional estimate

~~~math
       r_i-H\gg\frac1i\#\{\alpha:a_\alpha\le1/(16i)\}.                 \tag{7}
~~~

Reflect each root of modulus greater than one in the minimal polynomial to its reciprocal conjugate. In every monic multiple keep the other factor unchanged. The new norm is the original norm divided by $e^H$, by Parseval on the circle. Among the roots counted on the right of (7) take the distinct reflected or unchanged values $\gamma_1,\ldots,\gamma_l$. Their number is at least half the count since at most two roots give the same value. Assume $l>0$.

Let $v_j=(\gamma_s^j)_{s=1}^l$. On an interval of sites form the matrix $`M=\sum_j v_j v_j^*`$ and call $`v_j^* M^{-1}v_j`$ the leverage at site $j$. On an interval of at least $l$ sites the matrix is invertible by Vandermonde. Translating an interval does not change these numbers by the invertible diagonal action. Enlarging an interval can only decrease the leverage at each old site by the inverse order of positive definite matrices.

Write $L,R$ for the left and right leverages on $i$ sites. On $2i-1$ sites every site is an endpoint of a contained interval of $i$ sites. Since the sum of the leverages on $2i-1$ sites equals $l$ by the trace identity, $\max(L,R)\ge l/(2i-1)$. Deleting the left or right endpoint from $i$ sites gives two Gram determinants whose ratio is $\prod_s|\gamma_s|^2$, so

~~~math
          1-L=(1-R)\prod_s|\gamma_s|^2,\qquad
           0\le L-R\le2\sum_s(-\ln|\gamma_s|)\le l/(8i).
~~~

It follows that $R\ge 3l/(8i)$. Every reflected multiple has coefficient vector in the kernel of the matrix of columns $v_j$ and final coordinate one. The squared length of the projection of the final coordinate vector onto this kernel is $1-R$. Thus the coefficient norm is at least $(1-R)^{-1/2}$. Undoing reflection proves (7).

Take $N_0=\lfloor d e^{t/H}\rfloor$. In (6) the first $d$ terms of the sum contribute $\gg_z d$. For later terms use

~~~math
            \Phi_{8t}(r)-\Phi_{8t}(H)\gg_z\min(1,r-H)
                            \qquad(r\ge H).
~~~

Indeed $\Phi_{8t}'(r)\to1$ as $r\downarrow0$ by the explicit error function formula, and beyond a fixed small interval use monotonicity. Sum (7) from $d+1$ through $N_0$. Each conjugate supplies the harmonic sum through $\min(N_0,\lfloor1/(16a_\alpha)\rfloor)$, taken as zero for an empty range. This is at least $\ln(1+\min(e^{t/H},1/(d a_\alpha)))-O(1)$ by integral comparison. Together with the initial $d$ terms, the sum in (6) is therefore $\gg_z G$. Since $N_0\epsilon\ll_z d\sqrt H$, we get $\ln W_{N_0}\le-c_z G$ for some $c_z>0$.

The sequence $nD_t-\ln W_n$ is nonnegative and nondecreasing by log convexity. Thus for all $n\ge1$,

~~~math
        \tfrac12\ln A_n(z)\le nD_t-c_z G\,\mathbf1_{\{n\ge N_0\}} .
~~~

By (4), either test already requires $m\gg_z d/\epsilon$, hence $m/N_0\to\infty$. In the single-block test the same is true of the actual crossing index. In the Abel test $\Pr(N\ge N_0)=r^{N_0-1}\to1$. Taking the individual bound or the geometric average now proves (5).

## Extracting a block at the original density

The density change in (3) can be avoided in the direction from the Abel average to a block. Assume (1) and keep $z$ fixed with $H$ sufficiently small. Put $M=G/\epsilon$, so $m\gg_z M$ by (5). Then there is an integer $n$ with

~~~math
   \boxed{\displaystyle
       n\ll_z m\ln(e+m/M),\qquad
       \frac{\ln A_n(z)}{2n}\gg_z\epsilon(M/m)^2 .}                    \tag{8}
~~~

Thus the block has strictly positive log count even at equality in (1). If $m/M$ is bounded, a block of comparable length suffices. The right side in (8) also lower bounds $`D_*(z)`$ up to a constant by supermultiplicativity. In particular it is available in [the estimate for the limiting marked probability](the-long-width-excess-of-unused-marks-at-a-fixed-unit.md#finite-blocks-and-a-quantitative-abel-limit) without any change of density.

To see this, write $f_n=(\ln A_n(z))/2$. We have $f_n\le n\epsilon$ always and $f_n\le n\epsilon-c_z G$ for $n\ge N_0$. Since $N_0=o(M)$, on the interval $[a M,2a M]$ we have $f_n\le-c_z G/2$ for a fixed sufficiently small $a>0$ depending only on $z$. This interval has probability $\gg_z M/m$ for the geometric variable $N$ because $m\gg_z M$. Thus $`\mathbb E(-f_N)_+\gg_z GM/m`$. By (1) at least this much is needed in $`\mathbb E(f_N)_+`$.

For an integer $L$ the latter expectation on $N>L$ is at most $\epsilon(L+m)r^L$ by the geometric tail formula. Choose $L=\lceil C_z m\ln(e+m/M)\rceil$ with $C_z$ large. As $r^L\le\exp(-L/m)$, the tail is at most half the required positive contribution. Since $\mathbb E N=m$, at least one index through $L$ satisfies (8).

In fact one can replace $\epsilon$ by $D_t$ throughout the extraction, including in $M$, since (5) ensures $D_t>0$ and $m\gg_z G/D_t$. This yields

~~~math
                 D_*(z)D_*(u)\ge D_*(z)D_t\gg_z (G/m)^2 .
~~~

There is also a transfer in the other direction at the smaller density $u$. If $A_n(z)\ge1$, choose geometric mean length $m=n$. By (3) and Jensen for the linearly interpolated convex sequence $\ln W_j$,

~~~math
       \tfrac12\mathbb E\ln A_N(u)\ge\mathbb E\ln W_N
                         \ge\ln W_n\ge0 .
~~~

Thus (1) holds at $u$ with no increase in mean length.

## A remaining sign problem

It suffices to prove that for some fixed small $z>0$, at every unit with $H$ sufficiently small, at least one of the two tests succeeds by mean or actual length

~~~math
                m=d\,H^{-1/2}\exp(t/H) .
~~~

Indeed (5) rules this out as $H\to0$ since $G/d\to\infty$. For units with at least a fixed positive fraction of neutral conjugates, any fixed power $H^{-a}$ with $a\lt3/2$ works in place of $H^{-1/2}$. This is a sufficient target, with no claimed proof that a test succeeds at these lengths. A positive infimum of $H$ would make the condition for sufficiently small $H$ empty. At a fixed hyperbolic unit a successful block exists by the long-width theorem, with no uniform upper bound on its first occurrence from that argument.
