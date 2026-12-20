# Zeros of the prefix count at the factorial crossing

At one prescribed set size, mark each selected position in an initial block by a factor of $z$. The resulting polynomial has nonnegative integer coefficients. We prove a necessary count of its zeros near $1$ if uniform growth fails. The size of the block and the radius of the annulus can both be selected by finite counts before taking any roots.

## Two polynomials in the prime cycle

Take an odd $n$-bit prime $p$ and a multiplier $x$ of order at least $n$. Let $S_m$ be the natural log of the number of distinct subset sums of the first $m$ powers starting with one. Put $S=S_n$. For $W\subset[0,n)$ let $T(W)$ be the number of signings on the whole set with

~~~math
               \sum_{i\in W}\sigma_i=0,\qquad
               \sum_{i\in W}\sigma_i x^i=0\bmod p,\qquad
                          \sigma_i\in\{-1,1\}.
~~~

Use $T(\varnothing)=1$, $w(W)=2^{-|W|}T(W)$ and uniform expectation $\mathbb E_l$ on $l$-sets. Let $q$ be the first positive integer $h\le n/2$ such that
$(2h)^{2h}\mathbb E_{2h}T\ge(2h)!\binom{2h}h$.

For each $j=1,2$ use $k=2jq$, $a=k/n$ and $A_j=\mathbb E_k w^j$. Assume $q$ exists, $k\le n$ and $A_j>0$. For $1\le L\le n$ put

~~~math
  N_L(W)=|W\cap[0,L)|,\qquad
  F_L(z)=\sum_{|W|=k} T(W)^j z^{N_L(W)},\qquad
  M_L(z)=F_L(z)/F_L(1).
~~~

Denote the law on these sets weighted by $T^j$ by $\mathbb P_j$. In particular $M_L(0)$ is the chance of missing the entire block.

Define the following quantities separately for each $j$.

~~~math
 \begin{aligned}
   D={}&1+ka+|\ln A_j+k|
       +\ln\sum_{W\subseteq[0,n)}a^{|W|} w(W)^j
       \\ &\quad+j\ln(2(k+1))
          +\max_{n/2\le m\le n}|jS_m-am|,
   \\ L={}&\left\lceil n\sqrt{D/k}\right\rceil,\qquad
   R=(D/k)^{1/4},\qquad B=aL.
 \end{aligned}                                                       \tag{1}
~~~

Only use the length and radius when $D<k$.

**Theorem.** On any sequence of these inputs with $D/k\to0$, for every fixed $0\le u<v<\infty$,

~~~math
 \boxed{\displaystyle
   \#\{\zeta:F_L(\zeta)=0,\ uR<|\zeta-1|\le vR\}
             \ \sim\ \frac{v-u}{\pi}BR.}                              \tag{2}
~~~

Zeros are counted with multiplicity. Here $BR\sim k^{1/4}D^{3/4}\to\infty$. For each fixed $\eta>0$ all but $o(BR)$ of these zeros satisfy $|\Re\zeta-1|<\eta R$.

If uniform exponential growth of the ordinary subset sums fails, **both** choices of $j$ have $D/k\to0$ on the same sequence. In particular a bound by $(1/\pi-\epsilon)BR$ in the annulus $R<|\zeta-1|\le2R$ for either choice, with fixed $\epsilon>0$ at all sufficiently large inputs with sufficiently small $D/k$, would imply uniform growth. The proof does not establish such a bound.

## Checking the finite parameters

On the [long reductions at a small unit](recovering-the-end-gaps-at-a-moving-integer-crossing.md#varying-the-width), $S_m=mH+o(nH)$ uniformly through $n/2\le m\le n$ with $H\to0$ and $2q\sim nH\to\infty$. The [one- and two-signing estimates (5)](recovering-the-end-gaps-at-a-moving-integer-crossing.md#varying-the-width) give $\ln A_j=-j nH+o(nH)$. All binary equalities lift to the unit. The [weighted bound (7)](fractional-moments-of-balanced-signings-on-a-random-set.md#three-copies-at-variable-site-weights) applied there with constant weight $a$ bounds the log sum in (1) by $n(a-jH)_++o(nH)=o(k)$. These estimates verify the assertion about $D$.

In the rest of the proof we use just $D/k\to0$. Thus $k\to\infty$, $a\to0$, $a\le R^4$, $L/n\sim R^2$, $B\sim\sqrt{kD}$ and $D/B\sim R^2$.

## The upper bound on a marked block

In this section the block may be any set of $L=o(n)$ sites. We use a fixed constant $T_0>1$ and $1\le t\le T_0$. Uniformly,

~~~math
              \ln M_L(t)\le(1+o(1))aL(t-1),              \tag{3}
~~~

We will also use the bound $(1+o(1))a t$ on the inclusion probability of any one marked site after weighting by $t^{N_L}$.

Take $j$ independent pairs of uniform frequencies $\xi_b\bmod p$ and uniform angles $\phi_b$ in radians. Given these pairs, draw independent auxiliary signs $X_i$ with means $\prod_{b=1}^j\cos(2\pi\xi_b x^i/p+\phi_b)$. Then $\mathbb E\prod_{i\in W}X_i=w(W)^j$. With $U=|\sum X_i|/n$,

~~~math
        \mathbb E e^{kU}\le
             2(\cosh a)^n\sum_W (\tanh a)^{|W|}w(W)^j=e^{o(k)}
~~~

where the final log bound follows from (1) and $na^2=ka=o(k)$. Indeed expand both signs of the exponential and bound by the positive sum.

Let $K_d(Y)$ be the average product of entries on a uniform $d$-set of a real list $Y$. Reverse all $X_i$ when necessary to give mean $U$. This leaves every even product unchanged. Put $Y_i=tX_i$ on the marked sites and $Y_i=X_i$ elsewhere. Thus $\mathbb E K_k(Y)=A_j M_L(t)$.

We give details for controlling the signed kernels. Fix a sufficiently small $\gamma>0$ depending only on $T_0$. On $U<\gamma$ the mean of $Y$ has magnitude at most $2\gamma$ eventually. The same holds with $3\gamma$ after one deletion. The coefficient of degree $d=k$ or $k-1$ of $\prod(1+zY_i)$ on a pool of size $m=n$ or $n-1$ is bounded on using $|z|=d/(\gamma m)$ by

~~~math
         (\gamma m/d)^d \exp(3d+T_0^2d^2/(2m\gamma^2)).
~~~

This uses $|1+zY_i|\le\exp(\Re(zY_i)+|zY_i|^2/2)$. After division by $\binom md$ the result is at most $e^{-4k}$.

On $U\ge\gamma$ the [elementary symmetric estimates](a-lower-bound-at-the-first-position-from-the-second-moment-of-signings.md#elementary-symmetric-averages) applied to $Y/T_0$ show that through degree $k$ all averages are positive, their consecutive ratios are $U+O_{\gamma,T_0}(a+L/n)$ after rescaling, and deleting one site changes an average by a factor $1+O_{\gamma,T_0}(a)$. These estimates follow by separating out the deleted site and using induction on the degree. Thus

~~~math
         \ln K_k(Y)\le k\ln U+o(k)
~~~

uniformly there. For any fixed $\eta>0$ the contribution of $\gamma\le U\le1-\eta$ is at most

~~~math
          e^{o(k)}\exp\left(k\sup_{\gamma\le u\le1-\eta}
                                              (\ln u-u)\right)
                 \le e^{-(1+c_\eta)k}
~~~

for large $k$, by the exponential moment bound. The same bounds with a fixed additional factor apply to $Y_i K_{k-1}^{(-i)}(Y)$, where the superscript deletes site $i$. Choose $\eta\downarrow0$ slowly enough that all discarded absolute errors are at most $A_j e^{-c_n k}$ with $c_n k\to\infty$, using $\ln A_j=-k+o(k)$.

On the remaining region $U>1-\eta$, we have
$K_{k-1}^{(-i)}(Y)/K_k(Y)=1+o(1)$ uniformly. The probability of including a marked site $i$ under the new weights is

~~~math
                 a\,\frac{\mathbb E[Y_i K_{k-1}^{(-i)}(Y)]}
                            {\mathbb E K_k(Y)}
                   \le (1+o(1))a t ,
~~~

since the denominator is at least $A_j$. Sum over the marked sites and divide by $t$ to bound the derivative of $\ln M_L(t)$. This proves (3).

## Lower bounds on both sides of one

For a pool $I$ with $|I|\ge c n$, $c>0$ fixed, lying among the first $m$ sites, $m\ge n/2$, the [fixed-distance estimate (1)](../2026-12-16/packing-balanced-collisions-of-one-prescribed-sparse-arity.md) gives

~~~math
      \mathbb E_k^I w\ge\frac{e^{-S_m}}{k+1}-(Ck/|I|)^{k/2}
                          \ge \frac{e^{-S_m}}{2(k+1)} .             \tag{4}
~~~

Indeed the support on that pool has log size at most $S_m=O(k)$ and $a\to0$. Jensen gives the $`j`$th power of the final bound for $\mathbb E_k^I w^j$.

First take the initial block of length $L$ in (1). For every $0\le t\le1$, apply (4) on the last $n-L$ positions, which have the same counts as the first $n-L$ by multiplication by a power of $x$. We obtain

~~~math
 \begin{aligned}
    0\ge\ln M_L(t)&\ge\ln M_L(0)
       \\ &\ge\ln\frac{\binom{n-L}k}{\binom nk}
                   -jS_{n-L}-j\ln(2(k+1))-\ln A_j
       \\ &\ge -D-O(B(a+L/n)).
 \end{aligned}                                                       \tag{5}
~~~

The binomial log ratio is $-B+O(B(a+L/n))$, by summing the logarithms for the $L$ successive deletions. The $B$ cancels because $jS_{n-L}$ is compared to $a(n-L)$ in (1).

For $1\le t\le T_0$, write $M_L^0(t)$ for the same generating function for uniform $k$-sets. Retain the marked sites and include every other site independently with probability $1/t$, giving a pool $I$. For each $k$-set $W$ its inclusion probability in $I$ is $t^{N_L(W)-k}$. Consequently

~~~math
      A_j M_L(t)=\frac{t^k}{\binom nk}
                     \mathbb E_I\sum_{W\subseteq I,\,|W|=k} w(W)^j .
~~~

The uniform formula replaces $w^j$ by one and drops $A_j$. On $|I|\ge n/(2T_0)$ use (4) with $m=n$. The contribution of the complementary event to the uniform formula is at most $T_0^k e^{-c n}=o(1)$ by the binomial tail. Since $M_L^0(t)\ge1$, this gives

~~~math
               \ln M_L(t)\ge\ln M_L^0(t)-D-o(1).                    \tag{6}
~~~

Under the uniform law tilted by $t^{N_L}$ the inclusion probability at a marked site is at least $tk/(n+(t-1)L+tk)$. Indeed the odds equal $t e_{k-1}/e_k$ for the elementary symmetric sums in the other weights, and $k e_k\le (n+(t-1)L)e_{k-1}$. Integrating the log derivative yields

~~~math
     \ln M_L(t)\ge (t-1)B(1-O_{T_0}(a+L/n))-D-o(1).                  \tag{7}
~~~

These arguments also hold with any block length $L=o(n)$ for which $aL\gg D$. For the upper and lower estimates on $t\ge1$ the marked sites can be arbitrary.

## Counting the zeros

It follows from (3), (5) and (7) that at the length in (1),

~~~math
 \frac{\ln M_L(t)}B\longrightarrow(t-1)_+\quad (t\ge0).
~~~

We need the finer statement on a shrinking scale. Put $z=u+\mathrm i v$ and $U_R(z)=(BR)^{-1}\ln|M_L(1+Rz)|$. Since $a+L/n+D/B=O(R^2)$, on every fixed bounded real interval

~~~math
                     U_R(u)=u_++o(1)
~~~

uniformly. On every fixed bounded disk we have $U_R(z)\le u_++o(1)$ uniformly, by positivity of coefficients and $|1+Rz|=1+Ru+O(R^2)$ there.

For completeness these two bounds imply convergence in local area mean. On $|z|\le2K$ let $V=u_++\epsilon-U_R$ with $\epsilon\to0$ chosen so $V\ge0$ there. Then $V$ is superharmonic on each open half-disk, and $V=o(1)$ uniformly on the real segment. The [half-disk estimate (11)–(14)](the-shape-and-zeros-of-the-bessel-tilt-at-the-factorial-crossing.md#the-complex-zeros) applies. Indeed comparing at half the radius in a half-disk of radius $b\le2K$ bounds the integral of $|\cos\theta|V(be^{\mathrm i\theta})$ over the two semicircles by $O(V(b/2)+V(-b/2))$. This is the disk Poisson formula with odd reflection across the imaginary axis and boundary data truncated from above. Integrating in $b$ with weight $b^2$ gives integral $o(1)$ for $|u|V$ on the disk. In distributions,

~~~math
       \Delta V=dv|_{u=0}-2\pi\nu,\qquad
       \nu=\frac1{BR}\sum_{F_L(\zeta)=0}\delta_{(\zeta-1)/R}.
~~~

Test against $u^2\psi$ with a smooth nonnegative cutoff supported in the disk and equal to one on $|z|\le K$. The pairing is nonpositive. Moving the Laplacian to the test function gives $2\int V\psi+o(1)$ by the bound on $|u|V$. Thus $\int_{|z|\le K}V=o(1)$ as claimed.

Taking distributional Laplacians now gives convergence of the positive measures $\nu$ to $dv|_{u=0}/(2\pi)$. Smooth approximation gives the same limit on bounded annuli, since their boundaries have zero limiting mass. This proves (2) and the concentration about the imaginary direction.

## Error in a fixed annulus

The error in (2) can be bounded by $O_{u,v}(B R^{4/3})$. To see this, use $L$ from (1) and $\eta=C R$ in the auxiliary-sign argument. The log moment of $e^{kU}$ is $O(D)$, and for $U\ge\gamma$ the consecutive ratios give

~~~math
         \ln K_k(Y)\le k\ln U+O(k(a+L/n))
                         =k\ln U+O(kR^2).
~~~

Since $\ln U-U\le-1-(1-U)^2/2$, choosing $C$ sufficiently large leaves relative error at most $e^{-c kR^2}$ on the discarded region. Thus the inclusion bound becomes $(1+O(R))at$. On the rescaled real segment the error in $U_R$ is $O_K(R)$ by (3), (5) and (7). On the complex disk the upper error has the same order. In the area argument above take $\epsilon=O_K(R)$. The half-disk and cutoff estimates are linear in this error, so the local area error is $O_K(R)$ as well.

For each fixed positive radius, bound the disk indicator from either side by smooth functions changing across a strip of width $R^{1/3}$ with second derivatives $O(R^{-2/3})$. Testing the distributional Laplacian costs $O(R^{1/3})$ in normalized mass, and the strip has limiting line measure $O(R^{1/3})$. Taking the difference for the two disks gives the stated bound after multiplication by $BR$. A radius of zero needs no approximation because $F_L(1)>0$.
