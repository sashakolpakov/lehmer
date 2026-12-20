# An ordinary collision bound on every complex cycle

## Any set of distinct roots of unity

Let $z_1,\ldots,z_n$ be distinct complex roots of unity and let $B_i,B'_i$ be independent fair bits. Then

~~~math
 \boxed{\displaystyle
  \Pr\!\left(\sum_{i=1}^n B_i z_i=\sum_{i=1}^n B'_i z_i\right)
       \le e^{-0.166 n}.}                                             \tag{1}
~~~

The [earlier estimate](../2026-12-18/a-uniform-collision-bound-for-distinct-roots-of-unity.md) gives the stronger exponent $0.229$. Here we give an alternative estimate with a self-contained proof of the Gaussian correlation step and a rational check of the numerical bounds.

This includes $1,\zeta,\ldots,\zeta^{n-1}$ at every root of unity of order at least $n$. The constant exceeds the [log measure of the degree-ten example](../2026-12-15/a-logarithm-free-dyadic-degree-test-from-graeffe-coefficients.md#a-coefficient-below-the-lehmer-branch-certifies-a-smaller-measure). The proof estimates a Gaussian sum on the full cycle and passes to every subset of its positions. We give all numerical checks below.

## Passing from a subset to a cycle

Take a common order $r$ with $z_i^r=1$ for all $i$, and a primitive $r$-th root $\zeta$. Put

~~~math
 \Lambda_r=\{a\in\mathbb Z^r:\ \sum_{j=0}^{r-1}a_j\zeta^j=0\},
 \qquad \Theta(L)=\sum_{a\in L}2^{-\|a\|_2^2}.
~~~

For a position set $I$, let $L_I$ be the part of $\Lambda_r$ supported on $I$. Taking the $n$ positions corresponding to the given roots, the left side of (1) is at most $2^{-n}\Theta(L_I)$. Indeed each signed difference word on $I$ has probability $2^{-n}$ times $2$ to the negative of its squared length, and the Gaussian sum allows additional integer words.

We claim that $f(I)=\ln\Theta(L_I)$ is supermodular. For $L=L_{I\cap J}$ put $`F(x)=\sum_{v\in L}2^{-\|x+v\|_2^2}`$. Splitting by the common class of the sum and difference of two vectors modulo $2L$ gives

~~~math
 \begin{aligned}
   F(x)F(y)&=\sum_{c\in L/2L} A_c(x+y)A_c(x-y),
    \\ A_c(u)&=\sum_{v\in c}2^{-\|u+v\|_2^2/2}.
 \end{aligned}
~~~

In particular $\sum_c A_c(u)^2=F(u)F(0)$. Thus $2F(x)F(y)\le F(0)(F(x+y)+F(x-y))$. Sum over representatives of $L_I/L$ and $L_J/L$. Both sums and differences give bijections of the pairs of cosets with $(L_I+L_J)/L$ since $L_I\cap L_J=L$. This proves $f(I)+f(J)\le f(I\cap J)+f(I\cup J)$.

In a fixed order of the positions, the increment from inserting a position into any subset of its predecessors is at most the increment from inserting it after all its predecessors. Apply this to all $r$ cyclic translates of $I$. They have equal values of $f$, and each position occurs $n$ times. Since $f(\varnothing)=0$, we obtain

~~~math
                  \ln\Theta(L_I)\le\frac nr\ln\Theta(\Lambda_r).       \tag{2}
~~~

It remains to show $r^{-1}\ln\Theta(\Lambda_r)<0.5271$ since $\ln 2-0.5271>0.166$.

## Adding one prime to the cycle

For $s$ the product of the distinct prime factors of $r$, the normalized log Gaussian sums are identical for $r$ and $s$. Indeed split the exponents as $j+(r/s)k$ with $0\le j<r/s$. The first $r/s$ powers of $\zeta$ are independent over $\mathbb Q(\zeta^{r/s})$ by the cyclotomic degree formula. The kernel splits as an orthogonal direct sum of $r/s$ copies of $\Lambda_s$.

Hence take $r$ squarefree. For a divisor $m$ let $\Pi_m$ be orthogonal projection off the real span of $\Lambda_m$ and put $K_m=\Pi_m\mathbb Z^m$. For a prime $q$ not dividing $m$, index the $mq$ positions as products of an $m$-th root and a $q$-th root. An integer word, regarded as $q$ blocks in $\mathbb Z^m$, is in $\Lambda_{mq}$ exactly when their evaluations at the $m$-th roots are all equal. This follows from the degree $q-1$ over the $m$-th cyclotomic field and the sum of the $q$ roots being zero. Equivalently the projections of the blocks by $\Pi_m$ are equal. Projecting off the direct sum of the $q$ old kernels therefore leaves the diagonal copy of $K_m$, with lengths multiplied by $\sqrt q$.

For any lattice, its Gaussian sum on a translate is at most its centered sum. Indeed project the translation onto the span, then use Poisson summation there with nonnegative Gaussian Fourier coefficients. Applying this to each fiber gives

~~~math
                \Theta(\Lambda_{mq})
                \le\Theta(\Lambda_m)^q\,\Theta(\sqrt q K_m).
~~~

The same decomposition of the real kernel shows $\Pi_{mq}=\Pi_q\otimes\Pi_m$ in this indexing. Here $\Pi_q$ projects off the all-ones line. The first $q-1$ projected coordinate vectors form a lattice basis of $K_q$ since all $q$ sum to zero. The first $j$ of them have Gram determinant $1-j/q$, so the squared orthogonal lengths are $(k-1)/k$ for $k=q,q-1,\ldots,2$. Taking tensor products gives a basis for $K_m$ with squared orthogonal lengths

~~~math
    \mathcal L_m=\left\{\prod_{p\mid m}\frac{k_p-1}{k_p}:
                              2\le k_p\le p\right\},
~~~

counted with multiplicity, with $`\mathcal L_1=\{1\}`$. Indeed the tensor basis generates all projected integer columns. In lexicographic order the tensor product of the triangular basis changes is triangular with diagonal one, and the tensors of the orthogonal vectors remain orthogonal.

Write $\theta(x)=\sum_{k\in\mathbb Z}2^{-x k^2}$ for $x>0$. Successively projecting off the first basis vector and bounding translated sums by centered ones gives $\Theta(\sqrt q K_m)\le\prod_{z\in\mathcal L_m}\theta(qz)$. Append the primes dividing $r$ in increasing order. At prime $q$ write $m_q$ for the product of earlier primes dividing $r$. We have proved

~~~math
 \frac{\ln\Theta(\Lambda_r)}r
      \le\sum_{q\mid r}\frac1{qm_q}
                    \sum_{z\in\mathcal L_{m_q}}\ln\theta(qz).          \tag{3}
~~~

All products and sums with indices $p,q$ run over primes unless otherwise specified.

## A convergent bound for all later primes

The elementary estimate we need is

~~~math
                   \sqrt x\ln\theta(x)\le 0.79.                        \tag{4}
~~~

For $t=x\ln 2\le 3/2$, Poisson summation bounds the left side by

~~~math
    \frac12\sqrt{t/\ln2}\ln(\pi/t)
       +2\sqrt{t/\ln2}\frac{e^{-\pi^2/t}}{1-e^{-3\pi^2/t}}.
~~~

The first term has maximum $\sqrt{\pi/\ln2}/e<0.784$ and the second increases up to a value below $0.0041$. For $t\ge3/2$ use $`2\sqrt{t/\ln2}\,e^{-t}/(1-e^{-3t})`$, decreasing from a value below $0.665$. Both geometric bounds use $k^2\ge1+3(k-1)$ for $k\ge1$.

Put

~~~math
 \begin{aligned}
  g(p)&=\frac1p\sum_{k=2}^p\sqrt{\frac{k}{k-1}}
          =1+\frac{h(p)-1}p,
    \\ h(p)&=\sum_{j=1}^{p-1}(\sqrt{1+1/j}-1),
    \\ G(m)&=\prod_{p\mid m}g(p)=\frac1m\sum_{z\in\mathcal L_m}z^{-1/2}.
 \end{aligned}
~~~

We have $\frac12\ln p\le h(p)\le\frac12\ln p+0.14$. Indeed $0\le\sqrt{1+u}-1-\frac12\ln(1+u)\le u^2/8$ for $u\ge0$ by differentiation. The differences for $u=1/j$ through $j=10$ sum to less than $0.121$, and the remaining sum is at most $1/80$ by integration. In particular $g(p)>1$ for $p\ge11$.

For the product $m$ of primes at most seven dividing $r$, the part of (3) from primes $q\ge11$ is at most $G(m)T$ by (4), where

~~~math
         A(x)=\prod_{11\le p\lt x}g(p),\qquad
         T=0.79\sum_{q\ge11}\frac{A(q)}{q^{3/2}}.
~~~

Here every prime from eleven on can be included since all its factors in subsequent terms exceed one. We will show $T<0.272$.

Let $Q=10^6$ and $P(x)=\sum_{p<x}(\ln p)/p$. We use

~~~math
 \begin{aligned}
     P(x)&\le\ln x-0.90 &&(x\ge Q),
     \\ P(Q)&>12.483>\ln Q-1.334,\qquad A(Q)<59.7,
     \\ 0.79\sum_{11\le q\lt Q} A(q)q^{-3/2}&<0.202 .
 \end{aligned}                                                        \tag{5}
~~~

We prove the first inequality below. The others are finite arithmetic recorded at the end. For $q\ge Q$, writing $U(q)=\sum_{Q\le p<q}1/p$, the estimate on $h$ gives

~~~math
 \begin{aligned}
    \ln\frac{A(q)}{A(Q)}
        &\le \tfrac12(P(q)-P(Q))-0.86 U(q),
     \\ \frac{A(q)}{\sqrt q}
        &\le \frac{A(Q)}{\sqrt Q}e^{0.217-0.86 U(q)} .
 \end{aligned}
~~~

For decreasing $e^{-0.86 u}$, its left endpoint sum over the successive intervals $[U(q),U(q)+1/q]$ exceeds the integral over their union by at most $1/Q$ times the total drop, hence by at most $1/Q$. Therefore

~~~math
           T\le 0.202+0.79(0.0597)e^{0.217}(1/0.86+1/Q)<0.272.
~~~

For all sixteen subsets of $`\{2,3,5,7\}`$ the part of (3) through seven plus $0.272 G(m)$ is less than $0.5271$, as checked below. This completes the proof of (1) subject to (5) and the finite checks.

## The prime sum estimate for all large arguments

Define $\psi(x)=\sum_{p^k\le x,\ k\ge1}\ln p$ and $F(x)=\ln(\lfloor x\rfloor!)$. For $x\ge Q/3$ we first claim

~~~math
                      0.920x\le\psi(x)\le1.110x.                      \tag{6}
~~~

Use $D(x)=F(x)-F(x/2)-F(x/3)-F(x/5)+F(x/30)$. By counting the contributions of the prime powers to the factorials,

~~~math
 \begin{aligned}
  D(x)&=\sum_{p^k\le x,\ k\ge1}(\ln p)c(x/p^k),
    \\ c(y)&=\lfloor y\rfloor-\lfloor y/2\rfloor-\lfloor y/3\rfloor
                     -\lfloor y/5\rfloor+\lfloor y/30\rfloor .
 \end{aligned}
~~~

This function $c$ has period 30 and is constant between integers with value at the left endpoint. Checking the integers $0,\ldots,29$ gives values in $`\{0,1\}`$ and value one for $1\le y<6$. Hence $D(x)\le\psi(x)\le D(x)+\psi(x/6)$.

Integration gives $`|F(y)-(y\ln y-y)|\le1+\max(0,\ln y)`$ for $y>0$. For $y\ge1$ the sum lies between the integral of $\ln t$ from one to $\lfloor y\rfloor$ and that integral plus $\ln\lfloor y\rfloor$. Thus for $x\ge1$,

~~~math
   |D(x)-a x|\le5(1+\ln x),\qquad
   a=\frac{\ln2}2+\frac{\ln3}3+\frac{\ln5}5-\frac{\ln30}{30}
                               \in(0.9212,0.9214).
~~~

For the lower bound in (6) use this once. For the upper bound iterate down to arguments below one. The main terms sum to at most $6ax/5$ and $5(1+\ln x)(1+\ln x/\ln6)<0.002 x$ for $x\ge Q/3$, by checking the left endpoint and differentiating the ratio.

Let $`\{u\}=u-\lfloor u\rfloor`$. The total fractional error in the factorial identity for $x\ge Q$ is bounded by

~~~math
 \begin{aligned}
   \sum_{p^k\le x,\ k\ge1}(\ln p)\{x/p^k\}
    &\le\psi(x/3)+
            \sum_{j=1}^2\int_0^1
               \big(\psi(x/(j+t))-\psi(x/(j+1))\big)\,dt
      \\ &\le x\big(1.110(1/3+\ln3)-0.920(1/2+1/3)\big)
       <0.823x .
 \end{aligned}
~~~

Here for the powers exceeding $x/3$ we integrated the indicator of the fractional part exceeding $t$. Adding $F(x)$ and dividing by $x$ shows $\sum_{p^k\le x,\ k\ge1}(\ln p)/p^k\le\ln x-0.176$. The terms with $p\le31$, $k\ge2$ and $p^k\le Q$ alone sum to more than $0.727$. Subtracting these terms gives the first bound of (5).

## Finite arithmetic

The following check uses only integers and rational numbers. In the prime loop $D=10^{14}$ is the scale. The variable $h$ rounds each summand of $h(q)$ upwards, including updates at composite indices. The variables $A,B$ round the product and weighted sum upwards. To bound $P(Q)$ from below, write $q=2^b v$ with $1\le v<2$ and use $\ln 2>0.69314718$ and the first nine terms of $\ln v=2\sum_{j\ge0}t^{2j+1}/(2j+1)$, $t=(v-1)/(v+1)$, rounding downwards.

For the small primes the function that bounds $\ln\theta(z)$ uses $z\ge7/8$. The terms with $`|k|\ge6`$ sum to less than $10^{-8}$ by a geometric series. For the remaining exponentials use $e^{-u}\le(\sum_{j=0}^{20}u^j/j!)^{-1}$ with a lower bound on $u$. The log series above at $t<1/2$ has remainder below $10^{-8}$ after sixteen terms. The last loop checks the bound in (3) for each possible initial set of primes using the proved tail estimate.

~~~python
from fractions import Fraction as F
from math import isqrt
from itertools import product

D = 10**14
Q = 10**6
def up(x):
    return -(-x.numerator // x.denominator)

pr = bytearray([1])*Q
A = D
B = H = h = 0
for q in range(2, Q):
    h += 1 + isqrt(D*D*q//(q-1)) - D
    if not pr[q]:
        continue
    pr[q::q] = bytes(len(pr[q::q]))
    b = q.bit_length() - 1
    t = D*(q - 2**b)//(q + 2**b)
    L = b*69314718000000
    u = t
    for j in range(9):
        L += (2*u)//(2*j+1)
        u = u*t*t//(D*D)
    H += L//q
    if q >= 11:
        B += 1 + 79*A*D//(100*q*isqrt(D*D*q))
        A += 1 + A*(h-D)//(D*q)
assert H > 12483*D//1000
assert B < 202*D//1000 and A < 597*D//10

def theta_log(z):
    assert z >= F(7,8)
    y = D + 10**6
    for k in range(1,6):
        u = z*k*k*F(69314718,10**8)
        v = F(1)
        for j in range(20,0,-1):
            v = 1 + u*v/j
        y += up(2*D/v)
    t = F(y-D, y+D)
    assert 0 < t < F(1,2)
    return 2*sum(t**(2*j+1)/(2*j+1) for j in range(16)) + F(1,10**8)

for mask in product([0,1], repeat=4):
    L = [F(1)]
    m = 1
    cost = F(0)
    for q, use in zip([2,3,5,7], mask):
        if use:
            m *= q
            cost += sum(theta_log(q*z) for z in L)/m
            L = [z*F(k-1,k) for z in L for k in range(2,q+1)]
    g = sum(1 + isqrt((D*D)//z) for z in L)
    assert cost + F(272*g,1000*m*D) < F(5271,10000)
~~~
