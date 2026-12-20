# One Abel value and the first position at every prime

There is a uniform Tauberian estimate for a finite polynomial in the number of unused initial positions. The estimate works at every prime and for every sparse even size from the first factorial crossing onward. It allows recovery of an endpoint probability that may itself be tending to zero.

## A single evaluation

Take an odd $n$-bit prime $p$, a multiplier $x$ of order at least $n$ and positions $0,\ldots,n-1$. On a set $W$ of positions let $T(W)$ be the number of assignments $\sigma_i=\pm1$ such that

~~~math
        \sum_{i\in W}\sigma_i=0,\qquad
        \sum_{i\in W}\sigma_i x^i=0\bmod p .
~~~

Use uniform expectation $\mathbb E_k$ on $k$-sets, and take $q$ to be the least integer $1\le h\le n/2$ with

~~~math
        \frac{\mathbb E_{2h}T}{\binom{2h}h}\ge\frac{(2h)!}{(2h)^{2h}} .
~~~

Suppose the crossing exists. For $j=1,2$ put

~~~math
    G_j(z)=\frac{\sum_{|W|=k}T(W)^j z^{\min W}}
                   {\sum_{|W|=k}T(W)^j},
                \qquad b_j=G_j(0),\qquad a=k/n.
~~~

Thus $b_j$ is the probability of including position zero when the set is weighted by the number of its valid signings to power $j$. Use $0^0=1$.

**Theorem.** There are absolute constants $\delta>0$ and $C\ge1$ such that for all sufficiently large $n$, every eligible input and every even $2q\le k\le\delta n$, both denominators are positive. Uniformly for $1\le A\le1/a$,

~~~math
     \boxed{\displaystyle
           0\le \frac{b_j}{a}-A G_j(1-Aa)\le\frac{C}{A}.}           \tag{1}
~~~

In particular a single evaluation at $1-a$ satisfies

~~~math
     \boxed{\displaystyle
        \frac1{4C}\left(\frac{b_j}a\right)^2
                  \le G_j(1-a)\le\frac{b_j}a\le C .}                \tag{2}
~~~

For the application at $k=4q$, if uniform exponential growth of ordinary binary sums fails there are inputs with $a\to0$ and, for each fixed $A>0$,

~~~math
         G_1(1-Aa)\to\frac{1}{1+2A},\qquad
         G_2(1-Aa)\to0 .                                            \tag{3}
~~~

Indeed the [two end-gap laws (1)](recovering-the-end-gaps-at-a-moving-integer-crossing.md#one-signing-and-two-signings) give convergence of $(a/2)\min W$ to an exponential variable of rate one under the first law and divergence in probability under the second. Use $\ln(1-Aa)/a\to-A$. Thus **one positive lower bound for $G_2(1-a)$** at all sufficiently large inputs with $k=4q$, $a$ sufficiently small and $1/4\le G_1(1-a)\le 1/2$ would suffice. The estimate (2) identifies exactly what is needed at the first position to bound this Abel value away from zero.

## A bound on two prescribed sites

Write $w(W)=2^{-|W|}T(W)$. We claim that for $j=1,2$ in the stated range and any distinct sites $i,l$, under the law weighted by $w^j$,

~~~math
      \mathbb P_j(i\in W)\le C a,\qquad
      \mathbb P_j(i,l\in W)\le C a^2.                               \tag{4}
~~~

Take $j$ independent pairs of uniform frequencies $\xi_b\bmod p$ and uniform real angles $\phi_b\bmod 2\pi$. Given them take independent auxiliary signs $\epsilon_i$ with means $\prod_{b=1}^j\cos(2\pi\xi_b x^i/p+\phi_b)$. Then $\mathbb E\prod_{i\in W}\epsilon_i=w(W)^j$ by expanding the cosines, since each angle imposes one balance constraint and each frequency one sum constraint. For a pool $I$ of $m$ sites put

~~~math
         K_d^I=\binom md^{-1}[z^d]\prod_{i\in I}(1+z\epsilon_i).
~~~

Write $K_d$ for the full pool, so $\mathbb E K_k=\mathbb E_k w^j$.

### Uniform kernel estimates

Let $u$ be the absolute mean of the signs on $I$. Orient the signs so their mean is nonnegative, preserving even kernels and every absolute value. For the oriented signs the [Krawtchouk recurrence](a-tauberian-ratio-for-consecutive-sizes-of-disjoint-equal-sums.md#removing-the-averaging-at-two-consecutive-sizes) is

~~~math
       K_0^I=1,\qquad K_1^I=u,\qquad
       (1-d/m)K_{d+1}^I=u K_d^I-(d/m) K_{d-1}^I .
~~~

Fix $\rho=e^{-12}$. By taking $\delta$ small enough, for all $m\ge n-2$ and through degree $k\le\delta n$ this implies the following.

* If $u\le2\rho$, then $|K_d^I|\le(4\rho)^d$. For induction it suffices that $1/2+(d/m)/(4\rho)^2\le1-d/m$.
* If $u\ge\rho/2$, all oriented kernels are positive and their consecutive ratios lie between $u e^{-1/8}$ and $u e^{1/8}$. Indeed a preceding ratio at least $u/2$ bounds the next one between $(u-2d/(mu))/(1-d/m)$ and $u/(1-d/m)$, which suffices uniformly by decreasing $\delta$.

### Carrying the first lower bound to every later sparse size

Take $j=1$ and put $k_0=2q$. The factorial test gives

~~~math
         \mathbb E K_{k_0}=\mathbb E_{k_0}w
             \ge\frac{e^{-k_0}}{k_0+1}\ge e^{-2k_0}
~~~

by the factorial lower bound and maximality of the central binomial coefficient. For the full pool let $`E=\{u\ge\rho\}`$. The contribution of $E^c$ in absolute value is at most $(4\rho)^{k_0}$. Thus $\mathbb E(\mathbf1_E K_{k_0})\ge e^{-9k_0/4}$ since $k_0\ge2$. For even $k\ge k_0$ in our range the ratio estimates give on $E$

~~~math
          K_k\ge e^{-k/8}u^k
                    \ge e^{-k/4} K_{k_0}^{k/k_0}.
~~~

By Jensen applied to $\mathbf1_E K_{k_0}$, and paying for the complement once more,

~~~math
         \mathbb E_k w\ge e^{-5k/2}-(4\rho)^k\ge e^{-3k}.
~~~

Consequently for either auxiliary law

~~~math
           \mathbb E K_k=\mathbb E_k w^j\ge e^{-6k},\qquad
           \mathbb E|K_k|\le\mathbb E K_k+2(4\rho)^k .               \tag{5}
~~~

Here the second moment uses Jensen on the original sets. The absolute-value bound follows from positivity of the even kernel on $E$.

### Forcing the sites

For a prescribed set $R$ of size $t=1,2$, write $I=[0,n)\setminus R$. We have

~~~math
 \mathbb P_j(R\subseteq W)=
      \frac{\binom{n-t}{k-t}}{\binom nk}
      \frac{\mathbb E[(\prod_{i\in R}\epsilon_i)K_{k-t}^I]}
           {\mathbb E K_k}.
~~~

On $E$ the absolute mean stays above $\rho/2$ throughout the deletions for large $n$. At each deletion from a pool $J$ of size $m$,

~~~math
        K_k^J=(1-k/m)K_k^{J\setminus\{i\}}
                     +(k/m)\epsilon_i K_{k-1}^{J\setminus\{i\}}.
~~~

The second kernel on the right has absolute value at most $4/\rho$ times the first. Thus for sufficiently small $\delta$ the even kernel increases by at most a factor two upon deletion. Decreasing the degree by $t$ after the deletions costs at most $(4/\rho)^t$ by the ratios. Hence $|K_{k-t}^I|\ll K_k$ on $E$. On $E^c$ the absolute mean after deletion is below $2\rho$ and the bound $(4\rho)^{k-t}\ll e^{-6k}$ suffices. By (5) the quotient of expectations is bounded by an absolute constant. The binomial ratio is at most $a^t$, proving (4).

## From the polynomial to its constant term

Let $p_l=\mathbb P_j(\min W=l)$ for $l\ge0$, extending by zeros past the degree. Translation one step to the right preserves $T$ and bijects sets starting at $l$ which omit $n-1$ with sets starting at $l+1$. Therefore

~~~math
        0\le p_l-p_{l+1}=\mathbb P_j(\min W=l,\ n-1\in W)\le C a^2.
~~~

For $l<n-1$ this follows from (4). At and beyond $n-1$ both sides vanish since $k\ge2$. Thus $0\le b_j-p_l\le C a^2 l$. With $z=1-Aa$ we obtain

~~~math
      0\le \frac{b_j}a-A G_j(z)
         =A\sum_{l\ge0}(b_j-p_l)z^l
         \le C A a^2\frac{z}{(1-z)^2}\le C/A .
~~~

This proves (1). Put $d=b_j/a\le C$ by (4). Translation to the left of any successful set gives a successful set containing zero, so $d>0$. If $2C/d\le1/a$, take $A=2C/d$ in (1) and use $G_j(1-a)\ge G_j(1-Aa)$. This gives the lower bound in (2). Otherwise $G_j(1-a)\ge b_j=ad>d^2/(2C)$. The upper bound follows from (1) at $A=1$.

The error in (1) is uniform before passing to any limit of prime inputs. In particular one can first use a fixed large $A$ and then send $A$ to infinity to recover $b_j/a$ from limits at fixed parameters. A positive lower bound for the second polynomial in the range following (3) remains open.
