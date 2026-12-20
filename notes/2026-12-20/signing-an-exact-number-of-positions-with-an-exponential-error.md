# Signing an exact number of positions with an exponential error

Let $\beta$ be a nontorsion algebraic unit of degree $d$ with $H=\ln M(\beta)$. Take $n$ consecutive powers starting at one. For each set $K$ of positions put

~~~math
  T(K)=\#\left\{\sigma\in\{-1,1\}^K:
          \sum_{i\in K}\sigma_i=0,\quad
          \sum_{i\in K}\sigma_i\beta^i=0\right\},
          \qquad w(K)=2^{-|K|}T(K).
~~~

Thus a signing uses **every** selected position and has equally many signs of the two kinds. Write $\mathbb E_k$ for a uniform $k$-set and take $k$ even. Set

~~~math
 \begin{gathered}
   q=k/n,\qquad \delta=\min(q,1-q),\qquad
   \gamma(u)=\frac{-3\ln(1-u)-4\ln(1-u/2)}8,
   \\ W=\frac{d\ln^2(6n)}{n\delta^2},\qquad
      E=W+\sqrt{\delta H}\,e^{-\gamma(\delta)/H}.
 \end{gathered}
~~~

## The individual coefficient

Suppose $H\to0$, $\delta\ge 4H\ln(1/H)$ and $W=o(H)$. Uniformly in these sizes,

~~~math
 \boxed{\begin{aligned}
    \frac1n\ln\mathbb E_k w(K)^s&=-sH+O(E)
                                       &&(1\le s\le2),
    \\   \Pr_k\left(T(K)\ge 2^{k-1}e^{-n(H+CE)}\right)
                                 &\ge \tfrac14 e^{-CnE}
 \end{aligned}}                                                       \tag{1}
~~~

for an absolute $C$. In the probability statement one can also reduce the powers modulo any prime. The first line holds unchanged at reductions preserving ordinary binary equalities.

For $k$ a nearest even integer to $n/2$, the exponential term in $E$ is $O(\sqrt H e^{-\kappa/H})$ with $\kappa=\gamma(1/2)=(3\ln2+4\ln(4/3))/8$. This retains the exponent for [an independent fair mask](an-exponential-upper-bound-on-the-cost-of-finding-a-common-signing.md#at-a-unit-and-its-prime-reductions). Dividing $w$ by the fraction $2^{-k}\binom{k}{k/2}$ of balanced signings changes its logarithm by $O(\ln n)$, already covered in (1).

The Abelian direction is averaging the coefficients with binomial weights. The Tauberian step below recovers one exact coefficient by varying the density on successively shorter blocks. Balance forces every other coefficient to be zero, so comparison just with the neighboring coefficients would require care.

## A first moment at independent densities

Let $P_m(p)$ be the mean of $w$ when each position in a block of $m$ consecutive powers is included independently with probability $p$. Translating the block changes neither equation. Write $A_{m,j}=\mathbb E_j w$ on this block. We have

~~~math
             P_m(p)=\sum_{j=0}^m \binom mj p^j(1-p)^{m-j} A_{m,j}.
~~~

Use $D=d\ln(6n)$, $E_0=\sqrt{\delta H}\exp(-\gamma(\delta)/H)$ and $E_m'=D/(m\delta)+E_0$. For all $m\le n$ and $|p-q|\le\delta/20$ we claim

~~~math
                   |\ln P_m(p)+mH|\ll m E_m'.                       \tag{2}
~~~

To see this, use a Haar character of the additive power-basis lattice and write $y_i$ for its turn at the $`i`$th power. For $0<c\le 8$ and $c/H$ sufficiently large the [truncated Gaussian estimates (1) and (3)](a-truncated-gaussian-bound-for-each-new-phase-and-ordinary-binary-atoms.md#a-bound-for-every-ordering-of-an-integer-list) give

~~~math
 Z_m(c)=\mathbb E\exp\left(-c\sum_{i\lt m}\|y_i\|^2\right)
     \le \exp\left(-mH+O\left(m\sqrt{cH}\,e^{-c/(8H)}\right)\right).    \tag{3}
~~~

Indeed each log Gram increment is at least $H$ by the [monic shift argument](a-truncated-gaussian-bound-for-each-new-phase-and-ordinary-binary-atoms.md#ordinary-powers-and-their-largest-fiber). The lower integration limit in the error integral there is $c/(e^{2H}-1)=c/(2H)+O(c)$.

Take $t=0.9\delta$. Dropping the balance equation, Fourier inversion at density $t$ gives an upper bound on $P_m(t)$ by the integral of the product of $1-t+t\cos(2\pi y_i)$. Each factor is nonnegative and at most $`\exp(-8t\|y_i\|^2)`$, hence $P_m(t)\le Z_m(8t)$.

Color binary words by the pair consisting of their sum and their Hamming weight. The number $L$ of colors satisfies $\ln L\le mH+O(D)$ by the integral norm bound. In each embedding $z$ the sums have absolute value at most $m\max(1,|z(\beta)|)^m$. Cover these intervals or disks by cells of diameter less than one. Two distinct sums in the same cells would have difference of nonzero integral norm less than one in absolute value. The extra weight has at most $m+1$ values.

Flipping each bit of a fair word with probability $p$ preserves its color with probability $P_m(p)$. Therefore the [two-correlation inequality (2)](typical-ternary-returns-and-joint-equations-on-overlapping-masks.md#a-finite-comparison-for-any-partition) gives

~~~math
  (L P_m(t))^{-2r/(1-r)}\le L P_m(p)\le L P_m(t),
                 \qquad r=|1-2p|/(1-2t).
~~~

Here $1-r\gg\delta$. Combining the bounds proves (2) since

~~~math
             \delta^{-1}e^{-0.9\delta/H}\ll e^{-\gamma(\delta)/H}.
~~~

Indeed $\gamma(u)/u$ increases up to $2\kappa<0.81$ on $(0,1/2]$. For $u\le 1/50$ it is at most $5/(8(1-u))<0.64$. In this last range use $\exp(-0.26\delta/H)\le H^{1.04}\le\delta$.

## Recovering the coefficient by correcting the size

Write $b_{m,p}(j)=\binom mj p^j(1-p)^{m-j}$ and put $B_m=m\sqrt{\delta E_m'}$. We first show that when $|p-q|\le\delta/40$ and $m\ge C_0 D/\delta^2$, there is an even $j$ such that

~~~math
       |j-mp|\le C_1 B_m,\qquad
       b_{m,p}(j) A_{m,j}\ge \exp(-mH-C_1 m E_m').                    \tag{4}
~~~

The constants can be chosen by fixing $C_1$ large and then $C_0$ sufficiently large. Indeed $B_m/m=\sqrt{D/m+\delta E_0}$ can be made an arbitrarily small fixed multiple of $\delta$, since $E_0=o(H)=o(\delta)$.

For $v=p+C_2 B_m/m$, with $C_2$ a sufficiently large fixed constant, the ratio $b_{m,p}(j)/b_{m,v}(j)$ is decreasing in $j$. For $j\ge mv$ it is at most $\exp(-m D_{\rm KL}(v\Vert p))$ with binary relative entropy

~~~math
 D_{\rm KL}(v\Vert p)=v\ln(v/p)+(1-v)\ln((1-v)/(1-p))
                           \gg (v-p)^2/\delta.
~~~

The last estimate follows by integrating the second derivative $1/(v(1-v))$ twice. Both densities are in the range of (2). The contribution from these $j$ is at most $\exp(-c C_2^2 m E_m')P_m(v)$, less than a quarter of $P_m(p)$ by (2). The lower tail follows by using $v=p-C_2 B_m/m$. A largest remaining summand proves (4) because $m E_m'\ge\ln(6n)$ and odd indices contribute zero.

Reserve the last $\ell=\lceil C_0 D/\delta^2\rceil$ positions and take an even $j_0$ nearest $\ell/128$. Put $`q_*=(k-j_0)/(n-\ell)`$. Then $`|q_*-q|=O(\ell/n)=o(\delta)`$ by the width assumption. Partition the first $n-\ell$ positions into successive blocks by taking the integer part of half the remaining length while that length is at least $2\ell$, then taking the whole remainder. Each length is at least $\ell$, each preceding length is at most three times the next, and the last is less than $2\ell$.

Start with discrepancy $e=0$. On a new block of size $m$ apply (4) with

~~~math
                      p=q_*-e/m,
                \qquad e_{\rm new}=e+j-mq_*.
~~~

Thus $|e_{\rm new}|\le C_1 B_m$. Since $B_{3m}\le3B_m$ by the formula for $B_m$, induction gives $`|p-q_*|\le 3C_1 B_m/m`$ on every block. Taking $C_0$ large ensures the required range for $p$ throughout. In particular $`|j/m-q_*|\ll B_m/m`$.

For the chosen $j$ we can replace $p$ in (4) by $q$. Indeed the logarithmic cost is at most

~~~math
  m D_{\rm KL}(j/m\Vert q)
       \ll \frac{m}{\delta}\left((B_m/m)^2+(\ell/n)^2\right)
       =m E_m'+O\left(m(\ell/n)^2/\delta\right)
~~~

up to an absolute factor, by comparing with the binomial mass at its maximizing parameter $j/m$. Summing over the $O(\ln(6n))$ blocks costs $O(nE)$ since $\ell^2/(n\delta)=o(\ell)$.

The reserved block must contribute $r=j_0-e_{\rm final}$ sites. This is an even integer, and enlarging $C_0$ once more ensures $\ell/256\le r\le\ell/80$ because $|e_{\rm final}|\le 2C_1 B_\ell$. We only need **one** balanced return there. The [balanced collision bound (1)](../2026-12-16/packing-balanced-collisions-of-one-prescribed-sparse-arity.md) gives

~~~math
      A_{\ell,r}\ge \frac{e^{-\ell H-O(D)}}{r+1}
                                   -(38r/\ell)^{r/2}>0 .
~~~

Its cube coloring proof works in any abelian group, and the number of colors for the sum alone is at most $\exp(\ell H+O(D))$. The subtracted term is at most $\exp(-c\ell)$ for an absolute $c>0$, while $D/\ell\le 1/C_0$. Specifying one such signed set under density $q$ and fair signs costs $O(\ell\ln(2/\delta))=O(nW)$ in negative log probability.

Under independent retention at density $q$ require all the chosen block sizes and a balanced zero sum in each block. The events multiply and imply a balanced zero sum of size exactly $k$. We obtain

~~~math
               A_{n,k}\ge b_{n,q}(k)A_{n,k}
                              \ge \exp(-nH-O(nE)).                    \tag{5}
~~~

This step avoids paying the full width loss separately on a large number of equal blocks.

## From a signed count to a count of sets

For $0<u\le1/2$ set $G_u(y)=1-u\sin^2(\pi y)$. The [two chords for the fair mask](an-exponential-upper-bound-on-the-cost-of-finding-a-common-signing.md#a-second-quadratic-term-from-doubling) extend to

~~~math
 \begin{aligned}
     -\ln G_u(y)&\ge c_1\|y\|^2+c_2\|2y\|^2,
     \\ c_1&=-4\ln(1-u),\qquad
        c_2=-4\ln(1-u/2)+\ln(1-u),\qquad c_1+c_2=8\gamma(u).
 \end{aligned}                                                        \tag{6}
~~~

Indeed $-\ln G_u(\sqrt x)$ is concave for $0\le x\le1/4$. With $a=2/u-1\ge3$ and $z=2\pi\sqrt x$ the needed inequality is

~~~math
             \sin z(a+\cos z)-z(a\cos z+1)\ge0.
~~~

The left side starts at zero and has derivative $\sin z(az-2\sin z)\ge0$. The coefficient $c_2$ is nonnegative since $(1-u/2)^4\le 1-u$ on this range. The right side of (6) as a function of $`x=\|y\|^2`$ is convex on both intervals determined by $0,1/16,1/4$ and matches the left side at these three points. This proves (6). By Hölder and invariance of Haar measure under doubling, for every $b>0$ we obtain

~~~math
          \mathbb E\prod_{i\lt n} G_u(y_i)^b\le Z_n(8b\gamma(u)).
~~~

Sample now at independent density $q$. Drop balance for both signings in the second moment of $w$. Fourier inversion uses two independent Haar characters with turns $y_i,z_i$. At a site with turns $y,z$, the factor has absolute value at most

~~~math
 \begin{aligned}
 |1-q+q\cos(2\pi y)\cos(2\pi z)|
 &\le 1-\delta+\delta\cos(2\pi y)\cos(2\pi z)
 \\ &= 1-\delta\sin^2(\pi(y+z))-\delta\sin^2(\pi(y-z))
 \\ &\le G_\delta(y+z)G_\delta(y-z).
 \end{aligned}
~~~

The first inequality follows by comparing the squares for a number in $[-1,1]$ in place of the cosine product. The two new characters are independent Haar characters since the sum and difference map is surjective on a pair of tori. Conditioning on size $k$ costs at most $n+1$ since $k$ is a binomial mode. Equations (3) and (6) give

~~~math
       \mathbb E_k w^2\le(n+1) Z_n(8\gamma(\delta))^2
                       \le \exp(-2nH+O(nE)).                         \tag{7}
~~~

Together (5) and (7) give (1) by monotonicity of probability norms and the second moment inequality at half the mean.

## Higher moments on the same set

For an integer $h\ge2$ define $l=2^{h-1}$ and $\gamma_h=(l/h)\gamma(2\delta/l)$. In particular $\gamma_2=\gamma(\delta)$ and $\gamma_h\asymp\delta/h$. Whenever $hH=o(\delta)$ we have uniformly for real $1\le s\le h$

~~~math
 \boxed{\displaystyle
    \frac1{ns}\ln\mathbb E_k w(K)^s
        =-H+O\left(W+\sqrt{H\delta/h}\,e^{-\gamma_h/H}\right).}        \tag{8}
~~~

Indeed take $h$ independent characters and write $y$ for their vector of turns at one site. Use the $l$ sign vectors $\sigma$ modulo overall sign. The product of $h$ cosines is the mean of $\cos(2\pi \sigma\cdot y)$ over these vectors. Thus the absolute value of the site factor is at most

~~~math
     1-\frac{2\delta}{l}\sum_\sigma\sin^2(\pi\sigma\cdot y)
                     \le\prod_\sigma G_{2\delta/l}(\sigma\cdot y).
~~~

Average over bases of $h$ linearly independent sign vectors obtained from one basis by uniform coordinate sign changes. A basis exists since sign vectors span, and every sign class has inclusion probability $h/l$ by transitivity. Hence the product on the right, taken over all sites, is the geometric mean over bases of the products restricted to the basis and raised to power $l/h$. Hölder bounds its integral by the geometric mean of their integrals. Every basis matrix induces a surjection of tori, so each integral is at most $Z_n(8\gamma_h)^h$ by (6). Conditioning on size and using (3) gives the upper bound. For the lower bound use (5) and $\gamma_h\le 2\gamma(\delta)/h$ by convexity of $\gamma$. The ratio of the exponential error in (5) to the one in (8) is at most $\sqrt h\exp(-(1-2/h)\gamma(\delta)/H)$, bounded uniformly since $hH=o(\delta)$.

In particular (8) controls the upper tail as well. Under the standing assumptions including $W=o(H)$, for fixed $\lambda>0$, there is $c_\lambda>0$ such that

~~~math
        \Pr_k\left(w(K)\ge e^{-(1-\lambda)nH}\right)
                          \le e^{-c_\lambda n\delta}.                 \tag{9}
~~~

For this take $h=\lfloor b\delta/H\rfloor$ with a sufficiently small **fixed** $b>0$ in the upper-bound proof. Equation (3) applies since $8\gamma_h/H\ge 10/b$, and its error per copy is at most $C H b^{-1/2}e^{-5/(4b)}$. Make this less than $\lambda H/4$. The conditioning cost $\ln(n+1)/(nh)=o(H)$ follows from $W=o(H)$. Markov's inequality gives (9).

## A test using only two counts at one size

At a prime $p$ let $n=\lceil\log_2 p\rceil$ and let $x$ have order at least $n$. Use $x^i$ in the prime cycle instead of $\beta^i$ in $T(K)$, keeping balance as an integer equality. For one even size $k$ define

~~~math
      U=\frac{\#\{K:|K|=k,\ T(K)>0\}}{\binom nk},
       \qquad V=\frac{\sum_{|K|=k}T(K)}{2^k\binom nk},
       \qquad b=-\frac1n\ln V .
~~~

**Criterion.** Uniform exponential growth of the number of ordinary binary sums is equivalent to the following assertion. There are constants $0<\tau\le1/2$ and $c>0$ such that at every sufficiently large eligible input there exists an even $k$ with $\tau\le k/n\le1-\tau$ and

~~~math
               \boxed{\displaystyle
                 -\frac1n\ln U\ \ge\ c \exp(-\gamma(\delta)/b).}     \tag{10}
~~~

Count (10) as true when $U=0$. A fixed sufficiently small $\tau$ allows the size to be chosen after seeing the entire list. One can instead require that $k$ always be a nearest even integer to a single fixed fraction of $n$ in $(0,1/2)$.

To prove necessity, suppose ordinary growth holds. The [Sauer and translated dissociated set estimates](a-second-moment-for-one-common-signing-below-the-separation-threshold.md#a-criterion-using-just-one-equation-and-one-support-size) give an absolute $a_0>0$ such that for any sufficiently small fixed $t>0$ the sum over all signed returns of $t$ to the power of the support size is at most $\exp(4nt^2/a_0)$. Take $k$ nearest even to $tn$, using $q=k/n$ as the weight. Then

~~~math
          U\le\frac{\exp(4nq^2/a_0)}{\binom nk q^k}
                \le (n+1)\exp(4nq^2/a_0)(1-q)^{n-k}.
~~~

Taking $t$ small enough makes $-\ln U\gg n$, which proves (10) since its exponential factor is at most one.

For sufficiency suppose growth fails. By the [lift and choice of arbitrarily long prime reductions](an-exponential-upper-bound-on-the-cost-of-finding-a-common-signing.md#returning-to-the-single-experiment), we can take units with $H\to0$ and for each a prime of arbitrarily large bit length at which all ordinary binary equalities lift and the order is at least $n$. Every signed return is one such equality. Take the widths large enough that $W\le e^{-2/H}$ for all $\delta\ge4H\ln(1/H)$. On the whole range (1) now gives

~~~math
     b=H+O(E),\qquad -\frac1n\ln U\ll E
                         \ll\sqrt{\delta H}\,e^{-\gamma(\delta)/H}.
~~~

Here $E=o(H^2)$ uniformly since $\gamma(\delta)\ge5\delta/8$. Consequently $\gamma(\delta)/b=\gamma(\delta)/H+o(1)$. The left side of (10) divided by its exponential factor tends to zero uniformly, contradicting (10).

The same proof even allows the choice of size to extend towards both ends subject to $\delta\ge\min(\tau,5a\ln(1/a))$, with $a$ the log number of ordinary binary sums divided by $n$. Indeed $a=H+o(H^2)$ on the selected reductions. The formulation (10) with fixed $\tau$ uses just the two counts of balanced relations, once by support and once with multiplicities.

The estimates prove the implication from slow growth to many signable sets. Establishing the lower bound (10) on the cost of finding one remains open.
