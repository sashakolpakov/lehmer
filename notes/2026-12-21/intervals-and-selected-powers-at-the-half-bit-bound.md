# Intervals and selected powers at the half-bit bound

Take any odd prime $p$, nonzero $x$ modulo $p$, even $n\ge2$ and integer $k\ge1$. Draw $D$ as $k$ independent uniform positions in $[0,n)$. Write $H_a(D)$ for the collision entropy in bits of a sum of the indicated powers of $a$ with independent fair bits. Use the deficit from the [half-bit inequality](a-sharp-half-bit-bound-for-the-ratio-of-two-collision-counts.md#one-number-at-each-sample-size),

~~~math
     \Delta=\frac12-\frac{\mathbb E H_{x^2}(D)-\mathbb E H_x(D)}k,
       \qquad z_0=(\ln2)k/n .
~~~

For a uniform frequency $\xi\in\mathbb F_p$, put

~~~math
 s_i(\xi)=\sin^2(\pi\xi x^i/p),\qquad S_I=\sum_{i\in I}s_i,
    \qquad F_z(I)=-\log_2\mathbb E_\xi e^{-zS_I}.
~~~

All intervals here consist of integers. Let $\mathbb E_{I,z}$ denote expectation under the law proportional to $e^{-zS_I}$ and write $J_t=[0,t)$. All implicit constants are absolute.

## The two slopes

For every subset $I$ of any interval of length $2n$,

~~~math
 \boxed{\begin{aligned}
 F_z(I)&=\frac{z|I|}{2\ln2}+O(\Delta k) &&(0\le z\le z_0),
 \\ F_z(I)&\ge\frac{k|I|}{2n}-O(\Delta k) &&(z\ge z_0).
 \end{aligned}}                                                       \tag{1}
~~~

For every interval of length $0\le t\le2n$, translation leaves the answer unchanged and

~~~math
 \boxed{ F_z(J_t)=\frac{kt}{2n}+O(\Delta k)
                             \qquad(z_0\le z\le16k/n). }              \tag{2}
~~~

In particular the transition between these slopes is the same for every macroscopic interval. No degree, order or reduction hypothesis is needed.

### Thinning at the critical parameter

Write $y=x^2$ and let $f(l)$ be the mean collision entropy at $y$ for $l$ draws in width $n$. The [stride bound and imbalance estimate](a-sharp-half-bit-bound-for-the-ratio-of-two-collision-counts.md#a-saving-even-at-arbitrarily-large-widths) give

~~~math
     f(k)\ge k-2\Delta k,\qquad
      \mathbb E H_x(D)\le k/2+\Delta k,\qquad \sqrt k\ll\Delta k.
~~~

For the last estimate the imbalance bound suffices at large $k$. For completeness at bounded $k$, let $b(l)$ denote the mean at $y$ in width $n/2$. Splitting in two gives $f(k)\le2\mathbb E b(B)$ for $B\sim\mathrm{Bin}(k,1/2)$. By (4)–(6) of the linked proof with retention $0.7$, $\mathbb E H_x(D)\ge\mathbb E b(U)$ for $U\sim\mathrm{Bin}(k,0.7)$. Therefore $\Delta k\ge\mathbb E b(U)-\mathbb E b(B)\ge2^{-k}-0.3^k$ by monotonicity, stochastic domination and $b(1)-b(0)=1$.

Here is a thinning inequality allowing each proposal to be absent. Suppose the collision probability is $A$ if the proposal is absent and $A_i=A2^{-h_i}$ if it is present at position $i$. These quantities can already be averaged over later proposals. Convolution by a fair bit changes squared norm by a factor in $[1/2,1]$, so $0\le h_i\le1$. For $0\le\delta\le1$,

~~~math
 \log_2\big((1-\delta)A+\delta\mathbb E_i A_i\big)
     \le \log_2 A-\frac{\delta}{2\ln2}\mathbb E_i h_i .
~~~

This follows from $2^{-h}\le1-h/2$ and $\ln(1-u)\le-u$. The right side is the mean log collision probability after thinning to presence probability $\delta/(2\ln2)$. Iterate over $N$ independent proposals at $y$, each present with probability $\delta$ and uniform on $J_n$ if present. At each step the previously thinned prefix is fixed and later proposals are averaged inside the logarithm.

Put $S^y(\xi)=\sum_{i=0}^{n-1}\sin^2(\pi\xi y^i/p)$. By Fourier orthogonality the mean collision probability before thinning is $\mathbb E_\xi(1-\delta S^y/n)^N$. Taking $\delta=2z_0n/N$ for sufficiently large $N$ gives

~~~math
 -\log_2\mathbb E_\xi(1-\delta S^y/n)^N
      \ge \mathbb E f(\mathrm{Bin}(N,k/N))
      \ge f(k)-\sqrt k .
~~~

Indeed $f$ is 1-Lipschitz and the binomial variance is at most $k$. Pass to the limit and use Cauchy–Schwarz on $S_{J_{2n}}(\xi)=S^y(\xi)+S^y(x\xi)$ to get

~~~math
        F_{z_0}(J_{2n})
            \ge -\log_2\mathbb E_\xi e^{-2z_0 S^y}
            \ge k-O(\Delta k).                                      \tag{3}
~~~

### Positive correlations and the interval estimates

Allow a separate coefficient $z_i\ge0$ at each site. Under the corresponding tilt all $s_i,s_j$ have nonnegative covariance. Here is the sum of squares proof. Put $c_i(\xi)=\cos(2\pi\xi x^i/p)$ and $b_i(\xi)=\sin(2\pi\xi x^i/p)$. It suffices to show nonnegative covariance of $c_i,c_j$. Take the product of their differences on two independent tilted frequencies $\xi,\eta$. Write $\xi=u+v$, $\eta=u-v$, an invertible change modulo $p$. The product becomes $4b_i(u)b_j(u)b_i(v)b_j(v)$ and the joint weight is proportional to

~~~math
                   \exp\left(\sum_l z_l c_l(u)c_l(v)\right).
~~~

Expand the exponential. Each term integrates to a nonnegative coefficient times the square of a real average. The expansion is absolutely convergent.

Thus each tilted mean of $s_i$ decreases weakly when any coefficient increases, by differentiation. The derivative of the negative base-two log average in coordinate $z_i$ is this mean divided by $\ln2$. In particular it is between zero and $1/(2\ln2)$, its upper bound at zero. The shortfall from $\sum_i z_i/(2\ln2)$ is nondecreasing in every coordinate. This proves (1) by (3), translation and monotonicity.

For the upper bound at width $n$, use $e^{-u}\ge1-u$ and Fourier orthogonality again,

~~~math
 F_{k/n}(J_n)\le-\log_2\mathbb E_\xi(1-S_{J_n}/n)^k
       =-\log_2\mathbb E_D2^{-H_x(D)}
       \le k/2+\Delta k .
~~~

By (1) the gain between $z_0$ and $k/n$ is $O(\Delta k)$. Concavity in $z$ bounds the gain up to $16k/n$ by an absolute multiple of this. At fixed $z$ the increments of $F_z(J_t)$ in $t$ decrease, since adding a site costs less in the presence of more sites, and intervals translate. For $t\le n$ the secant from $n$ to $2n$ is a lower bound on all the preceding increments. For $n\le t\le2n$ use $F_z(J_t)\le(t/n) F_z(J_n)$. Together with (1) these give (2).

## A single site inside or outside

For $0<\epsilon\le1$ take $z=(1+\epsilon)z_0$. Then

~~~math
 \boxed{\begin{aligned}
  \mathbb E_{J_n,z}s_i &\ll \Delta/\epsilon
                  &&(n/4\le i\le3n/4),
  \\ 0\le \mathbb E_{J_n,z} c_j
      &\le \frac{\epsilon}{1+\epsilon}+O(\Delta)
                  &&(n\le j\le3n/2\ \text{or}\ -n/2-1\le j<0).
 \end{aligned}}                                                      \tag{4}
~~~

The interior estimate with $\epsilon=1$ continues to hold for all $z\ge2z_0$. For the first line, concavity and (2) give

~~~math
 \mathbb E_{J_t,z} S_{J_t}
   \le (\ln2)\frac{F_z(J_t)-F_{z_0}(J_t)}{z-z_0}
   \ll \Delta n/\epsilon                                             \tag{5}
~~~

for every $t\le2n$. Take $t=\lceil n/4\rceil$. For each $0\le r<t$ the interval $i-r+J_t$ lies in $J_n$. Removing the other coefficients only increases the mean at $i$. Average the resulting bounds over $r$ and use (5) divided by $t$.

For $n\le j\le3n/2$, adding the intervening sites and then increasing the coefficient at $j$ can only decrease its mean. Hence

~~~math
 \frac z{\ln2}\mathbb E_{J_n,z}s_j
     \ge F_z(J_{j+1})-F_z(J_j)
     \ge \frac{F_z(J_{2n})-F_z(J_j)}{2n-j}
     \ge \frac{k}{2n}-O(\Delta k/n).
~~~

On the left add sites in the opposite direction, using length $n-1-j$ before adding $j$. This proves (4). At $\epsilon=\sqrt\Delta\le1$ both errors from the limiting cosine values one inside and zero outside are $O(\sqrt\Delta)$.

In particular a single exterior power $x^j$ in (4) written as an integer combination of the indicated interior powers requires coefficient sum in absolute value $\gg\Delta^{-1/2}$. Use $\epsilon=1$ and the triangle inequality in $L^2$ on the pointwise bound $`|\sin(\pi\xi x^j/p)|\le\sum_i |a_i|\,|\sin(\pi\xi x^i/p)|`$ for such a representation. For deficits bounded away from zero the statement follows from at least one nonzero coefficient.

## Representing many powers with one denominator

Let $I$ consist of $m$ distinct indices in an interval of length $2n$. Let $1\le t\le2n$ and suppose a common nonzero scalar $c\in\mathbb F_p$ and an integer matrix $Z$ satisfy

~~~math
        c(x^i)_{i\in I}= Z(x^j)_{j\in J_t}\pmod p.
~~~

A translation of the source can be absorbed into $c$. With Euclidean operator norm,

~~~math
             \boxed{ m-t\ll (1+\|Z\|_{\rm op}^2)\Delta n. }           \tag{6}
~~~

Indeed by (2) and (5) at $2z_0$ there is an absolute $A$ such that

~~~math
 W=\{\xi:S_{J_t}(\xi)\le A\Delta n\},
       \qquad |W|\ge p2^{-kt/(2n)-O(\Delta k)} .
~~~

Its tilted probability is at least $1/2$ by Markov, and the unnormalized weight is at most one. In the other direction (1) at $z_0$ gives, for every $B\ge0$,

~~~math
       |\{\xi:S_I(\xi)\le Bn\}|
             \le p2^{-km/(2n)+Bk+O(\Delta k)}.                       \tag{7}
~~~

Let $v(\xi)$ list the centered representatives of $\xi x^j/p$ modulo one at the source sites. Then $`4\|v(\xi)\|^2\le S_{J_t}(\xi)`$ and $`S_I(c\xi)\le\pi^2\|Zv(\xi)\|^2`$ by integrality. Apply (7) to $cW$ to prove (6).

One can also discount a few large singular values. For every $\lambda>0$, writing $\sigma_l$ for the singular values of $Z$,

~~~math
   \frac{k(m-t)}{2n}
    \le O((1+\lambda^2)\Delta k)
                   +\sum_{\sigma_l>\lambda}\log_2(3\sigma_l/\lambda). \tag{8}
~~~

To see this, project $Zv(W)$ onto the left singular directions with $\sigma_l>\lambda$. It lies in an ellipsoid with semiaxes $R\sigma_l$ for $R=\sqrt{A\Delta n}/2$. Cover by balls of radius $R\lambda$ using a maximal separated set. The balls of half that radius around its centers have disjoint interiors and lie in the ellipsoid enlarged by a factor $3/2$. Comparing volumes bounds the number by the product of the factors in (8), with one ball if there are no such directions. In the largest class subtract a single fixed frequency of that class. The projected differences have norm at most $2R\lambda$ and the remaining directions also contribute norm at most $2R\lambda$. Apply (7) to the resulting distinct frequencies multiplied by $c$, using the differences of the centered vectors before applying $Z$. This proves (8).

## Gaps in a modular relation

Suppose $U,V\in\mathbb Z[T]$ and

~~~math
        U(x)=x^a V(x)\ne0\pmod p,\qquad a+\deg V\le n,
                \qquad g=a-\deg U>0 .
~~~

Writing $`\|P\|_\infty=\max_{|u|=1}|P(u)|`$, one has

~~~math
        \boxed{g\ll\Delta n(\|U\|_\infty^2+\|V\|_\infty^2).}          \tag{9}
~~~

Take $t=a+\deg V$ and $c=V(x)$. Represent $cx^i$ for $0\le i<a$ by shifts of $V$ and for $a\le i<t+g$ by shifts of $U$. All shifts fit in $J_t$, and $t+g\le2n$. Each block of rows has operator norm bounded by the respective circle supremum, by extending input vectors by zero and using Parseval for convolution. Apply (6), observing that the supremum of a nonzero integer polynomial is at least one.

For example, in an inclusion-minimal signed relation on $r$ sites of span at most $n$, every split between successive sites has nonzero partial sum. Translate the first site to zero and apply (9) at each split. Each gap is $O(r^2\Delta n)$ and the span is $O(r^3\Delta n)$. These restrictions hold at the original prime. They do not exclude long relations with many terms.

## Exterior Fourier coefficients after a polynomial multiplier

The exterior estimate improves away from the ends, even at a fixed tilt above the transition. Fix $2z_0\le z\le16k/n$. For an integer polynomial $P$ of degree $w<n$ with $c=P(x)\ne0$ modulo $p$, put

~~~math
      a_t(j)=\mathbb E_{J_t,z}\cos(2\pi\xi c x^j/p).
~~~

Then

~~~math
 \boxed{\begin{aligned}
  \sum_{j=n}^{2n-1} a_n(j)&\ll w+\Delta n\|P\|_\infty^2 ,
  \\ 0\le a_n(j)&\ll\frac{w+\Delta n\|P\|_\infty^2}{\ell}
             &&(\ell\in\mathbb Z_{\ge1},\quad n+\ell\le j\le2n-\ell).
 \end{aligned}}                                                       \tag{10}
~~~

In particular every fixed nonzero integer multiple of a power a fixed fractional distance into this exterior interval has cosine mean $O(\Delta)$, with a constant depending on the multiple and the distance, when the multiple is nonzero modulo $p$. Sine means vanish by symmetry.

To prove (10), take $n\le t\le2n$. The positive correlation proof applies with any extra character, so $a_t(j)\ge0$ and enlarging the tilted interval only increases the expectation at a fixed character. Let $I=J_{t-w}\cup[t,2n)$. Multiplication by $c$ permutes the frequencies. In the expectation defining $F_{z_0}(I)$ evaluate $S_I$ at $c\xi$ and change from the uniform law to the tilt on $J_t$. Jensen's inequality gives

~~~math
 F_{z_0}(I)\le F_z(J_t)
             +\frac1{\ln2}\mathbb E_{J_t,z}
                       \big(z_0 S_I(c\xi)-z S_{J_t}(\xi)\big).
~~~

On the first block $`S_{J_{t-w}}(c\xi)\le(\pi^2/4)\|P\|_\infty^2 S_{J_t}(\xi)`$ by the same convolution bound as in (9). By (5) and monotonicity its mean is $`O(\Delta n\|P\|_\infty^2)`$. The other block has mean $(2n-t-\sum_{j=t}^{2n-1}a_t(j))/2$. Use (1) on $I$ of size $2n-w$ and (2) on $J_t$ to obtain

~~~math
              \sum_{j=t}^{2n-1}a_t(j)\ll w+\Delta n\|P\|_\infty^2 .
~~~

This proves the first estimate at $t=n$. Now take $t=n+\ell$. For each $0\le u<\ell$, the translated interval $u+J_n$ lies inside $J_t$, so $a_t(j+u)\ge a_n(j)$ by translation and positive correlations. The $\ell$ indices lie in $[t,2n)$, proving the second estimate.
