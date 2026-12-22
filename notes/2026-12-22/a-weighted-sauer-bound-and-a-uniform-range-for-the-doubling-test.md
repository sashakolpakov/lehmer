# A weighted Sauer bound and a uniform range for the doubling test

Use the [doubling test on a prescribed number of powers](a-doubling-test-on-a-prescribed-number-of-random-powers.md). Let $p$ be an odd $n$-bit prime and $x$ of order at least $n$. Choose $T$ uniformly among the $k$-subsets of $[0,W)\cap\mathbb Z$ with $W=Dk\le n$, $D\ge2$ and $k$ even. Let $E$ be the passing event. We give a uniform range in which

~~~math
       \boxed{\displaystyle
        \Pr(T\text{ dissociated})^{1/k}\longrightarrow1 .}             \tag{1}
~~~

Dissociated means all binary subset sums are distinct. This implies $E$ for large $k$, since then all the transformed coefficients equal one. It also gives the alternative sign test.

For **every** sequence $k\to\infty$, (1) holds uniformly in the prime and multiplier if

~~~math
      \boxed{\displaystyle
       \liminf D\left(\frac{\ln\ln k}{\ln k}\right)^3
                                >\frac{4\ln 3}9 .}                     \tag{2}
~~~

In particular for $`k=2\lfloor\log_2 n\rfloor`$ the sufficient order of $D$ is $(\ln\ln n/\ln\ln\ln n)^3$. This lets $D$ grow with $n$. It leaves open the required order of limits in which $D$ is fixed as $n$ tends to infinity.

We give two finite estimates on arbitrary lists first. The first uses the mean log number of attainable sums before saturation and admits a choice of digit alphabet. The second uses the mean log number of signed relations. Neither requires an algebraic lift.

## A weighted Sauer inequality

For a list $`(y_i)_{i\in V}`$ in an arbitrary abelian group, choose integers $`b_i\ge2`$. Let $Y(V;\mathbf b)$ count the distinct sums with digit $`j_i\in\{0,\ldots,b_i-1\}`$ at $i$. Then

~~~math
       \boxed{\displaystyle
       Y(V;\mathbf b)\le
          \sum_{A\subseteq V,\ A\text{ dissociated}}
                         \prod_{i\in A}(b_i-1) .}                       \tag{3}
~~~

Equivalently the fraction of available sums among the digit words is at most the probability of ordinary binary dissociation under independent retention of position $i$ with probability $`1-1/b_i`$. For binary digits this is the [binary Sauer bound](../2026-12-19/one-step-loss-of-the-signed-walk-and-uniform-binary-growth.md#from-the-independent-set-to-the-full-support). For a repeated nonzero weight of infinite order both sides of (3) are $`1+\sum_i(b_i-1)`$.

### A stronger count of boxes with all sums distinct

Let $Q$ denote the digit box $`0\le j_i<b_i`$. For each $t\in Q$ put $`Q_t=\{j:0\le j_i\le t_i\}`$ and let $`S(j)=\sum_i j_i y_i`$. We claim

~~~math
       \boxed{\displaystyle
           |S(Q)|\le\#\{t\in Q:S\text{ is injective on } Q_t\}.}       \tag{4}
~~~

This implies (3) by grouping the vectors $t$ according to their supports, which must be binary dissociated. More generally for integers $`1\le a_i<b_i`$, retain $i$ with probability $`1-a_i/b_i`$ independently. The fraction $`|S(Q)|/|Q|`$ is at most the probability that all sums with digits $`0,\ldots,a_i`$ on the retained sites are distinct. Indeed take a uniform $t\in Q$ and retain $i$ when $`t_i\ge a_i`$.

To prove (4) map the formal real basis vector $`e_j`$ of each word to the basis vector indexed by $S(j)$. The rank of this map is $`|S(Q)|`$. Identify the domain with polynomials of coordinate degrees below $`b_i`$ by sending

~~~math
           e_j\longmapsto X^j,\qquad X_i=\lambda_i(1+z_i),
~~~

where $`\lambda_i`$ are distinct positive primes. This is an invertible affine change of variables. For every $t$ on which injectivity fails, choose a nonzero difference vector $c$ with $`|c_i|\le t_i`$ and $`\sum_i c_i y_i=0`$. Write $c=c^+-c^-$ using the positive and negative parts. The kernel contains

~~~math
        (X^{c^+}-X^{c^-})X^u,
                        \qquad 0\le u_i\lt b_i-|c_i|,
~~~

since these are differences of two words with the same reading. Set $`d_i=b_i-1-t_i`$. Since $`d_i<b_i-|c_i|`$, the allowed $X^u$ span a space containing $z^d$. Thus the kernel contains

~~~math
                   (X^{c^+}-X^{c^-})z^d.
~~~

The factor in parentheses has nonzero constant term by unique factorization. The unique lowest degree monomial is therefore $z^d$, with nonzero coefficient. Distinct defective boxes give distinct lowest monomials, so all these kernel vectors are independent by considering the least total degree in any proposed dependence. Subtracting their number from the dimension of the domain proves (4).

## Two finite probability bounds

Take any population of $W$ group elements. Write $`P_k`$ for the probability that a uniform $k$-subset is dissociated. Let $V$ be a uniform $r$-subset with $k\le r\le W$. For a common alphabet size $b$ put

~~~math
      L_r(b)=r\ln b-\mathbb E\ln Y(V;b),\qquad
      X\sim\mathrm{Bin}(r,1-1/b).
~~~

Averaging (3), using Jensen and sampling a uniform subset of $V$ by independent retention gives

~~~math
       \boxed{\displaystyle P_k\ge e^{-L_r(b)}-\Pr(X\lt k).}           \tag{5}
~~~

Indeed the retained set is uniform conditional on its size, and dissociation probability decreases with size. Consequently (1) holds whenever $r=O(k)$, $`L_r(b)=o(k)`$ and $r(1-1/b)\ge (1+\delta)k$ for some fixed $\delta>0$, by the exponential binomial tail. This includes the ordinary binary count at $r\ge(2+2\delta)k$ and the ternary count at $r\ge(3/2+3\delta/2)k$. The mean log count may also be replaced by the smaller mean Shannon entropy of the digit sum with sites visible.

For the second bound let $Z(V)$ count all signed returns on $V$, with coefficients in $`\{-1,0,1\}`$ and the zero vector included. Put $`G_r=\mathbb E\ln Z(V)`$. For $`k\le l<r`$ and $a>0$,

~~~math
      \boxed{\displaystyle
       P_k\ge\binom lk^{-1}
          (1-G_r/a)_+\left(1-e^a(l/r)^{l-k+1}\right)_+ .}            \tag{6}
~~~

In fact with probability at least $`(1-G_r/a)_+`$ we have $Z(V)\le e^a$. On this event a uniform $l$-set inside $V$ contains a signed relation of support at least $l-k+1$ with probability at most $e^a(l/r)^{l-k+1}$ by a union bound. Otherwise delete the support of a longest relation. There is no relation on the remaining sites, since adding one to the deleted relation would increase its support. The remaining set contains at least one dissociated $k$-set. Sampling a uniform $k$-set inside the $l$-set gives (6).

Thus if $`G_r=o(k)`$ at $r=\lceil(1+\delta)k\rceil$ for **any** fixed $\delta>0$, (1) holds. Choose $l=k+\lceil\eta k\rceil$ for $`0<\eta<\delta`$, then $a$ a sufficiently small positive constant times $k$. The two positive parts tend to one. The cost $k^{-1}\ln\binom lk$ has upper limit at most $\eta\ln(\mathrm e(1+\eta)/\eta)$. Take $\eta$ arbitrarily small.

## The arithmetic range

Let $D,k$ tend to infinity with $W=Dk\le n$. Write

~~~math
        g(w)=\left(\frac{\ln\ln w}{\ln w}\right)^3.
~~~

First consider $W\le n/(4\ln n)$. Define $`H_*`$ as the least log Mahler measure among nontorsion units of degree at most $W$ whose minimal polynomial divides **every** nonzero signed relation polynomial on this interval and vanishes at $x$ modulo $p$. When there is no signed relation put $`H_*=\infty`$. For $W>n/(4\ln n)$ use instead the local cutoff

~~~math
        H_*=\min\big(\{1/100\}\cup
           \{\ln M(\beta):\ \beta\text{ a nontorsion unit},
              \ \deg\beta\le n/20,\ P_\beta(x)=0\bmod p\}\big)
~~~

where $`P_\beta`$ is the minimal polynomial. In both ranges we claim that

~~~math
                      \liminf D H_*>\ln3
                           \quad\Longrightarrow\quad (1).           \tag{7}
~~~

### Exact transfer on the shorter interval

If the whole interval is dissociated there is nothing to show. Otherwise divide one nonzero signed relation by its lowest monomial and adjust the sign to obtain a monic integer polynomial $R$ of degree below $W$ with constant term $\pm1$. Choose a monic irreducible factor $P$ vanishing at $x$ modulo $p$. Its root $\beta$ is a unit, with

~~~math
                       M(\beta)\le M(R)\le\sqrt W
~~~

by multiplicativity, Jensen's inequality on the circle and Parseval.

The root cannot be a root of unity. If its order were $h$, reduction would imply $x^h=1$ and $h\ge n$. Yet

~~~math
       h/\varphi(h)
          \le\prod_{\ell\mid h,\ \ell\ {\rm prime}}(1+\ell^{-1})
                       \prod_{j=2}^\infty(1-j^{-2})^{-1}
          \le 2\sum_{j\mid h}j^{-1}\le 2(1+\ln h).
~~~

Thus $\deg P=\varphi(h)\ge n/(2(1+\ln n))>W$ for large $n$. This also covers orders above $p^{1/3}$.

For every signed relation polynomial $Q$ on the interval, the algebraic integer $Q(\beta)$ has norm divisible by $p$, by reduction at the common root $x$. Its absolute norm is at most

~~~math
              W^{\deg P} M(\beta)^{W-1}
                \le W^{3W/2}\le e^{3n/8}\lt p
~~~

eventually. Hence $Q(\beta)=0$. The converse follows by reduction. This proves existence in the definition of $`H_*`$, with finitely many candidate factors of $R$, and equality of all binary partitions.

### Applying the largest fiber bound

Choose fixed $\theta,\delta>0$ with $`(1+\delta)\ln3<\theta<\liminf D H_*`$, and set $r=\lceil(1+\delta)k\rceil$. In the longer range apply the [largest fiber estimate (2)](../2026-12-20/the-largest-fiber-after-choosing-the-digits-on-a-random-set.md#the-largest-mass) with scale $\sigma=\theta/D$. The population size times the scale is $\theta k$. The number $Z(V)$ is bounded by the largest fiber at alphabet size three, since translating the digits by one just translates the sum. Thus $\ln Z(V)=o(k)$ in probability, and $Z(V)\le3^r$ gives $`G_r=o(k)`$.

In the shorter range choose the unit above with log measure $`H_*`$. On a subsequence where $`H_*\to0`$, first take a uniform population of size $`m'=\lfloor\theta k/H_*\rfloor\le W`$ within the interval. Then sample $V$ inside this population. The unit version of the same largest fiber estimate is uniform in the population, with $`m'H_*\sim\theta k`$. The law of $V$ is uniform on the full interval and exact transfer preserves the count of signed returns. Again $`G_r=o(k)`$.

If $`H_*`$ stays bounded below by a positive constant, the interval has log binary support bounded below by a positive constant times $W$. Indeed at the lifting unit the [triangular Gaussian bound](../2026-12-19/a-single-collision-or-bounded-expansion-at-one-fixed-stride.md#the-exact-cost-of-the-fixed-cutoff) gives this at every width. The [translated dissociated set estimate (3)](a-doubling-test-on-a-prescribed-number-of-random-powers.md#counting-long-signed-relations) now excludes relations using any fixed positive fraction of a uniform $r$-set with probability tending to one. Hence $\ln Z(V)=o(k)$ in probability by counting signed words of support $o(k)$, and again $`G_r=o(k)`$. These subsequence arguments cover every sequence. Apply (6) to prove (7).

### An unconditional choice of the width

Use the [Dobrowolski bound with Louboutin's constant](https://arxiv.org/pdf/1211.3110#page=2). For nontorsion units of degree at most $w$ it gives a log measure of at least $(9/4-o(1))g(w)$ uniformly as $w\to\infty$, by eventual monotonicity and positivity at bounded degrees. In the shorter interval range take $w=W$. In the longer range take $w=n$ and use $\ln W\sim\ln n$. Thus in both ranges

~~~math
                           H_*\ge(9/4-o(1))g(W).
~~~

Along any subsequence with $Dg(W)$ bounded we have $D=O((\ln W)^3)$, so $\ln k=\ln W-\ln D\sim\ln W$ and $g(W)\sim g(k)$. Consequently (2) implies the strict hypothesis in (7) on all subsequences, proving the uniform assertion.
