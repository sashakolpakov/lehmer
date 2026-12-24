# A Poisson law for shared positions at the minimum in the prime cycle

## A test using ordinary subsets

Let $n=2^j$. Among odd primes $p$ with $`\lceil\log_2 p\rceil=n`$ and elements $x$ of order at least $n$ modulo $p$, take a pair minimizing

~~~math
    S=\ln\left|\left\{\sum_{i\in A}x^i\bmod p:
                                  A\subseteq[0,n)\right\}\right| .
~~~

Write $s=S/n$, $L=\ln(1/s)$ and, for concreteness, take

~~~math
          r=\lfloor S e^{-\sqrt L}\rfloor,\qquad q=s^2/4 .
~~~

On a set $I$ of available positions choose **uniformly among all ordered pairs** $(A,B)$ of $r$-subsets of $I$ with equal sums. Pairs with $A=B$ are included. Put $C=A\cap B$. Write $`P_r(I)`$ for the number of possible pairs.

**Theorem.** If uniform exponential growth of the ordinary subset count fails, there are infinitely many $j$ along which $s\to0$ and the following hold for **every** minimizing pair and every $I\subseteq[0,n)$ of size $n-o(n)$.

1. For every $K\subset I$ with $`|K|\le r/2`$ and every $i\in I\setminus K$,

~~~math
      \boxed{\displaystyle
       \Pr(i\in C\mid K\subseteq C)=(1+o(1))q.}                      \tag{1}
~~~

2. For any $J\subseteq I$ with $`q|J|=O(1)`$, the law of $C\cap J$ has total variation distance $o(1)$ from that of independent inclusions with probability $q$. In particular, if $`q|J|\to a<\infty`$, then $`|C\cap J|`$ converges in law to a Poisson variable of mean $a$.
3. For $`q|J|\to\infty`$, the count $`|C\cap J|`$ divided by $`q|J|`$ converges in probability to one. For each fixed $u>1$,

~~~math
        \ln\Pr(|C\cap J|\ge u q|J|)
           =-\left(u\ln u-u+1+o(1)\right)q|J|.                      \tag{2}
~~~

All of this also holds with $r$ replaced by any integer sequence satisfying

~~~math
          r=o(S),\qquad \ln(S/r)=o(L/\ln L).
~~~

The assertions use the same sequence of widths and are uniform in the sequential sense. In particular $r/(ns^2)\to\infty$ here. The [earlier bound on the number of matches](where-the-gaussian-moments-must-break-down.md#a-quarter-of-the-positions-at-the-specified-order) concerns pairs of lists at orders comparable to $ns^2$.

For a finite test fix $I=[0,n)$ and use the displayed choice of $r$. Take the first $\lfloor 4/s^2\rfloor$ positions, when this many exist. The fraction of pairs with **no** common position there must tend to $1/e$. For instance it would suffice to show that at every sufficiently large dyadic width with $s$ small enough, at least one minimizing input has this fraction outside $[0.36,0.38]$. The separation is open.

## What is known at the chosen widths

Use the [selection at the original prime width, (1)–(2)](../2026-12-19/selecting-an-irreducible-polynomial-at-the-original-prime-width.md#the-conclusion-at-one-prime) under failure of uniform growth. It gives a nontorsion unit $\alpha$ of degree $D$ with $H=\ln M(\alpha)$, for every minimizing pair at the selected widths, with

~~~math
       H/s\to1,\qquad D\ln(20n)\ll S s^{1/3}/L=o(r).
~~~

Indeed the cited width-doubling loss is $O(S/j)$ and $\ln n=j\ln2$. Also $s\gg(\ln j/j)^3$ there, so $ns^2\to\infty$. Equality of binary sums is preserved in both directions. Work on the Haar character torus of $\mathbb Z[\alpha]$ with $`z_i=\chi(\alpha^i)`$. The same argument below applies to any sufficiently long list at a unit with $H\to0$ and these size conditions, taking $s=H$.

For $I$ as above define

~~~math
             X=\sum_{i\in I}z_i,\qquad
             E_l=\sum_{\substack{A\subseteq I\\ |A|=l}}\prod_{i\in A}z_i.
~~~

Orthogonality gives $`\|E_l\|_2^2=P_l(I)`$. For every fixed $`0<\lambda<1`$ we have

~~~math
                     \ln\int\exp(\lambda H|X|)=o(r).                 \tag{3}
~~~

Indeed take a fixed finite net of angles fine enough that one projection of $X$ times $`\lambda_*=(1+\lambda)/2`$ is at least $`\lambda|X|`$. The integral for each projected exponential is bounded by that for zero phase by taking absolute values in its Fourier expansion. The [uniform pressure rate (1)](a-uniform-rate-below-the-transition-by-additive-energy.md) bounds its log by $`nH\exp(-c_{\lambda_*}\ln(1/H)/\ln\ln(1/H))=o(r)`$.

## Concentration under the squared coefficient

For any $l\asymp r$ we prove

~~~math
    \ln\|E_l\|_2=l\ln(2/H)+o(l),\qquad
    \frac{\|X E_l\|_2}{\|E_l\|_2}=(2+o(1))l/H.                      \tag{4}
~~~

First take $w=\lfloor 2l/H\rfloor=o(n)$. Some complete interval of length $w$ has $w-o(w)$ available sites, by averaging on disjoint intervals. Their $l$-subsets have at most $\exp(2l+o(l))$ distinct sums by shifting and [boxing the conjugates](where-the-gaussian-moments-must-break-down.md#the-two-parts-of-the-list). Cauchy–Schwarz and the binomial estimate give

~~~math
          P_l(I)\ge \binom{w-o(w)}{l}^2 e^{-2l-o(l)}
                            =\exp(2l\ln(2/H)+o(l)).                  \tag{5}
~~~

On the other hand Cauchy's coefficient bound on $`\prod_{i\in I}(1+u z_i)`$ gives for any fixed $b>0$, on the circle $`|u|=bH`$,

~~~math
             |E_l|^2\le (bH)^{-2l}\exp(2bH|X|+n b^2 H^2).
~~~

This uses $`\ln|1+u z_i|\le\Re(u z_i)+|u|^2/2`$. Since $nH^2=o(l)$, taking $b=\lambda/2$ in (3) and letting $\lambda\uparrow1$ proves the first part of (4).

To prove the second, put $`Y=H|X|/l`$. Under the probability density $`|E_l|^2/P_l(I)`$ the mean of $Y^2$ tends to four. Indeed on $Y\le2-\epsilon$ choose $b=1/(2-\epsilon)$ for fixed $`0<\epsilon<1`$. By (3) and (5) the probability has log divided by $l$ at most

~~~math
           -2\ln(2b)+(2b-\lambda)(2-\epsilon)+o(1).
~~~

As $\lambda\uparrow1$ this tends, apart from the vanishing error, to $`2\ln(1-\epsilon/2)+\epsilon<0`$. On $Y\ge2+\epsilon$ take $b=1/(2+\epsilon)$ and $\lambda>2b$. The corresponding expression at $2+\epsilon$ tends to $`2\ln(1+\epsilon/2)-\epsilon<0`$. The upper estimate remains valid with the factor $Y^2$ in the integral since $y^2\exp(-( \lambda-2b)ly)$ is decreasing for $y\ge 2+\epsilon$ eventually. This proves (4).

## Consecutive sizes and prescribed positions

Multiplication by $X$ gives

~~~math
        X E_{l-1}= l E_l+\sum_{i\in I}z_i^2 E_{l-2}(I\setminus\{i\}).
~~~

We show that the repeated-site term is negligible in norm. Its norm is at most $`n\sqrt{P_{l-2}(I)}`$ by the triangle inequality and monotonicity of counts. Each equal-sum pair of size $l-2$ can be enlarged by adding the same new site on both sides, with at most $l-1$ preimages after forgetting this site. Consequently

~~~math
  \frac{P_{l-2}(I)}{P_{l-1}(I)}
       \le\frac{l-1}{|I|-2(l-2)}\ll l/n .
~~~

The repeated-site norm divided by $`(l/H)\sqrt{P_{l-1}(I)}`$ is $O(H\sqrt{n/l})=o(1)$. Using the second assertion of (4) at $l-1$ gives the ratio

~~~math
      \boxed{\displaystyle
           \frac{P_{l-1}(I)}{P_l(I)}=(1+o(1))H^2/4.}                \tag{6}
~~~

Moreover deleting any one site changes the norm of $`E_{l-1}`$ by at most $`\sqrt{P_{l-2}(I)}=o(\sqrt{P_{l-1}(I)})`$. Thus the numerator in (6) may use $`I\setminus\{i\}`$.

Given $K\subseteq C$, remove $K$ from both members. The result is uniform on equal-sum pairs of size $`l=r-|K|`$ in $I\setminus K$. The probability in (1) is exactly $`P_{l-1}(I\setminus(K\cup\{i\}))/P_l(I\setminus K)`$. Since $l\asymp r$ and $`|I\setminus K|=n-o(n)`$, (6) proves (1). This step needs the ratio estimate. An $o(l)$ error in the logarithm of a count alone would not control adjacent sizes.

## From prescribed matches to their law

Write $`m=|J|`$, $`V=|C\cap J|`$, $\mu=mq$ and $`k_0=\lfloor r/2\rfloor`$. For some $\xi=o(1)$, iterating (1) gives for every $T\subseteq J$ with $`k=|T|\le k_0`$,

~~~math
              ((1-\xi)q)^k\le\Pr(T\subseteq C)
                                     \le ((1+\xi)q)^k.               \tag{7}
~~~

When $\mu$ stays bounded, compare the point probabilities for $C\cap J$ and an independent sample by inclusion-exclusion. For each fixed size $a$ of a candidate set, truncate after $b$ further sites. For each $0\le j\le b$ the summed absolute differences of the $j$-th terms over all candidate sets are at most

~~~math
         \binom ma\binom{m-a}j q^{a+j}\, o(1)=o(1),
~~~

using (7). By the alternating bounds the summed errors for both laws together are at most $2(2\mu)^{a+b+1}/(a!(b+1)!)$ eventually. Let $b\to\infty$, and then sum over sizes, truncating the size by the bounded first moments. This proves total variation convergence. The binomial limit gives the stated Poisson law.

For $\mu\to\infty$ use (7) for one and two sites to get $V/\mu\to1$ in mean square. For any fixed $t>0$, expand $e^{tV}=(1+z)^V$ with $z=e^t-1$. Through order $`k_0`$, the expected series lies between the corresponding truncations of $(1+(1\pm\xi)qz)^m$. Both truncations have log equal to $\mu(z+o(1))$, since $`k_0/\mu\to\infty`$ and the omitted terms are bounded by the tail of $`\sum_k (2\mu z)^k/k!`$. The actual contribution above $`k_0`$ is at most

~~~math
       e^{tr}\Pr(V\ge k_0)
          \le e^{tr}(2\mathrm e\mu/k_0)^{k_0}=o(1).
~~~

Hence $\mu^{-1}\ln\mathbb E e^{tV}\to e^t-1$ for all $t>0$. The upper bound in (2) follows at $t=\ln u$. For the lower bound tilt by $e^{tV}$ with $t=\ln v$ for $v>u$. The limit at $t$ and at $t\pm h$ for small fixed $h>0$ implies $V/\mu\to v$ in tilted probability by exponential Markov bounds. Undo the tilt on $u\le V/\mu\le v+(v-u)$ and let $v\downarrow u$. This proves (2).

## Sizes of the large classes on the same inputs

On the full interval let $`b_i`$ be the sizes of the equal-sum classes of $r$-subsets, in nonincreasing order. At every size in the theorem, for real $`p_0\ge2`$ and for ranks with $\ln i/r\to c\in[0,2]$,

~~~math
 \boxed{\begin{aligned}
    \frac{1}{p_0r}\ln\sum_i b_i^{p_0}
                      &= L+\ln\frac{p_0}{p_0-1}+o(1),
    \\ \frac{\ln b_i}{r}
               &= L+\begin{cases}
                     0 & 0\le c\le1,
                     \\ 1+\ln c-c & 1\lt c\le2
                    \end{cases}
                   +o(1).
 \end{aligned}}                                                       \tag{8}
~~~

For the first upper bound put $`a=p_0/(p_0-1)`$ and $v=\lambda H/a$ for fixed $`\lambda<1`$. The Fourier coefficients of $`\prod_{j<n}(1+v z_j)`$ are nonnegative and include at least $v^r$ times the corresponding size of each class. By Hausdorff–Young,

~~~math
   v^r\left(\sum_i b_i^{p_0}\right)^{1/p_0}
       \le\left\|\prod_{j\lt n}(1+v z_j)\right\|_a
       \le \exp(nv^2/2)\left(\int e^{\lambda H|X|}\right)^{1/a}
       =\exp(o(r)).
~~~

Let $\lambda\uparrow1$. Using $`i b_i^{p_0}\le\sum_j b_j^{p_0}`$ and minimizing $`\ln a-c/p_0`$ gives the rank upper bound.

For the lower bound apply the [short initial interval argument](the-largest-classes-at-every-exponential-rank.md#many-distinct-large-classes-in-a-short-interval) with $w=\lfloor u r/H\rfloor$ for fixed $u>1$. Its first paragraph uses just $w\le n$, $r\to\infty$ and $D\ln(20n)=o(r)$. Among $r$-subsets of that interval there are at least $\exp(ur-o(r))$ distinct sums having classes of size at least $\exp(r(L+1+\ln u-u)-o(r))$. Indeed the box bound leaves at least half the subsets in classes this large, and the [target mass bound](../2026-12-20/the-largest-mass-of-a-set-of-targets-for-a-sum-of-powers.md#the-bound-at-every-prime) at sampling ratio $1/u$ rules out covering that half by $\exp((u-\delta)r)$ targets for any fixed small $\delta>0$. Let $u$ decrease to $\max(1,c)$ from above. Taking $c=a$ and including the first $\lfloor e^{ar}\rfloor$ ranks proves the moment lower bound in (8).

These estimates are unconditional for the stated unit model. Their simultaneous occurrence at all minimizers on the selected prime widths is a necessary consequence of failure of uniform growth. They leave the existence of such widths open.
