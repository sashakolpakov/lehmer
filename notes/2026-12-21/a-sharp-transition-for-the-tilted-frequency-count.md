# A sharp transition for the tilted frequency count

## An alternative at the prescribed threshold

Let $p$ be an $n$-bit odd prime and $x$ a multiplier of order at least $n$. With $s=1/4$ and distance to zero in turns, put

~~~math
 \phi(y)=1-4\|y\|,\qquad S(u)=\sum_{i=0}^{n-1}\phi(ux^i/p),
 \qquad \mathcal C=\{u\in\mathbb F_p:S(u)\ge sn\}.
~~~

Write $C=|\mathcal C|$, $B=\ln(p/C)$, $g=B/n$ and $R=\ln(C^3/\mathcal E(\mathcal C))$, where $\mathcal E$ counts ordered solutions of $u_1+u_2=u_3+u_4$ in the set. With uniform expectation define

~~~math
    L(t)=\ln\mathbb E e^{tS},\qquad
    \Delta(t)=B-snt+L(t),\qquad
    \Delta=\inf_{t\ge0}\Delta(t).
~~~

Thus $\Delta$ is the difference between the actual negative log probability and the best lower bound given by exponential Markov. It is nonnegative. We prove at every such prime, with an absolute constant,

~~~math
                     \boxed{\qquad R+\Delta\gg B^2/n .\qquad}         \tag{1}
~~~

In fact (1) allows any list of $n$ residues in place of the powers. The subsequent consequences use the power structure.

Let $\mathbb P_t$ be the law with density $\exp(tS-L(t))$ relative to uniform, and $q(t)=\mathbb P_t(\mathcal C)$. Consider any sequence on which

~~~math
                 n\to\infty,\qquad g\to0,\qquad R=o(B^2/n).          \tag{2}
~~~

Such a sequence would defeat the quadratic energy saving without the [correction from two binary word lengths](a-quadratic-gain-for-a-binary-subset-sum-average-at-every-prime.md#a-comparison-involving-only-two-word-lengths-and-additive-quadruples). There is a unique $t_0>0$ with $q(t_0)=1/2$ for all sufficiently large $n$. Along (2),

~~~math
 \boxed{\begin{aligned}
       t_0&\asymp B/n,
       \\ \mathbb P_{t_0}(sn\le S\le sn+c B)&\le \exp(-c B^2/n),
       \\ L''(t_0)&\gg B^2 .
 \end{aligned}}                                                       \tag{3}
~~~

The change of $q$ from $1/4$ to $3/4$ takes place in an interval of length $O(1/B)$. There is also a zero of the ordinary polynomial

~~~math
                \sum_{u\in\mathbb F_p} z^{p(n+S(u))}
~~~

within $O(n/(pB^2))$ of $e^{t_0/p}$. All constants are absolute. We do not rule out this transition, so (1) leaves open the quadratic estimate for $R$ alone.

## Selecting individual harmonics

Use $e(y)=e^{2\pi\mathrm i y}$ and the absolutely convergent expansion

~~~math
        \phi(y)=\sum_{\ell\ge1,\ \ell\ {\rm odd}} c_\ell \Re e(\ell y),
          \qquad c_\ell=\frac8{\pi^2\ell^2},\qquad\sum_\ell c_\ell=1 .
~~~

We first show, for $0<t\le2$,

~~~math
                  1+R+\Delta(t)\gg n t^2.                            \tag{4}
~~~

Write $E_0=1+R+\Delta(t)$. By [Balog–Szemerédi–Gowers](https://arxiv.org/abs/2308.10245) and [Plünnecke–Ruzsa](https://arxiv.org/abs/1101.3507) there is a nonempty $D\subseteq\mathcal C$ with

~~~math
             \ln(p/|D|)\le B+O(1+R),\qquad
             \ln\frac{|D+D|+|D-D|}{|D|}\ll1+R .
~~~

Take $Y$ uniform on $D$ and put $\chi_{i,\ell}(u)=e(\ell ux^i/p)$, $a_{i,\ell}=\mathbb E\chi_{i,\ell}(Y)$. Let $Z$ consist of a sufficiently large fixed number of observations $Y+Y_j$ with independent copies $Y_j$ of $Y$, independent of $Y$. Their mutual information with $Y$ is $O(1+R)$ by the doubling bound, since the conditional entropy given $Y$ is $\ln|D|$ per observation. The [posterior mean estimate (2)](a-finite-energy-inequality-for-weighted-character-sums.md#from-energy-to-a-set-of-characters) gives

~~~math
     b_{i,\ell}=\mathbb E\left|\mathbb E(\chi_{i,\ell}(Y)\mid Z)\right|
         \ge |a_{i,\ell}|+c_0\min(|a_{i,\ell}|,1-|a_{i,\ell}|) .
~~~

The same absolute $c_0>0$ works for all characters with this one observation list.

Given $Z$, rotate each harmonic separately so that its conditional mean is nonnegative real. The log integral of the rotated sum at $t$ under the uniform law is at most $L(t)$. Indeed expand the exponentials into characters and remove the phases by the triangle inequality. The unrotated coefficients are nonnegative, and truncation in $\ell$ followed by uniform convergence justifies the argument. The relative entropy inequality on the conditional law, averaged over $Z$, therefore gives

~~~math
             t\sum_{i,\ell}c_\ell b_{i,\ell}
                 \le L(t)+\ln(p/|D|)+\mathsf I(Y;Z)
                 \le snt+O(E_0).
~~~

But $\sum_{i,\ell}c_\ell\Re a_{i,\ell}\ge sn$ by membership in $\mathcal C$. It follows that

~~~math
  \sum_{i,\ell}c_\ell\min(|a_{i,\ell}|,1-|a_{i,\ell}|)\ll E_0/t,
       \qquad \sum_{i,\ell}c_\ell|a_{i,\ell}|\le sn+O(E_0/t).
~~~

Select the pairs $J$ with $|a_{i,\ell}|\ge1/2$. The last two bounds give

~~~math
        \sum_{(i,\ell)\in J}c_\ell\le sn+O(E_0/t),\qquad
        \sum_{(i,\ell)\in J}c_\ell\Re a_{i,\ell}\ge sn-O(E_0/t).     \tag{5}
~~~

Since $c_1>s$, at least an absolute positive fraction of the $n$ first harmonics are omitted unless $E_0\gg nt$, which already proves (4).

Jensen on $D$ gives a lower bound $snt-B-O(E_0)$ on the uniform log integral at $t$ restricted to the sum of the pairs in $J$. Restore the omitted first harmonics. Each adds at least

~~~math
          \ln\int_0^1\exp(t c_1\cos(2\pi y))\,dy
                  \ge \ln(1+t^2 c_1^2/4)\gg t^2
~~~

to the log integral, by retaining the continuous constant term and using Fourier positivity. Restoring the remaining harmonics can only increase it. Hence $L(t)\ge snt-B-O(E_0)+c_2nt^2$ for an absolute $c_2>0$, proving (4).

All steps in (4) hold on any finite abelian group with arbitrary characters in place of the first harmonics, using their $\ell$-th powers for the higher harmonics. On the product of $j$ copies of the group, use the sum of the $j$ scores and start the extraction with $\mathcal C^j$. Every member has score at least $jsn$, which is all the membership argument needs. The quantities $R,B,L(t)$ for this calculation all multiply by $j$. Dividing (4) by $j$ and letting $j\to\infty$ gives

~~~math
                   R+\Delta(t)\gg nt^2\qquad(0\lt t\le2).               \tag{6}
~~~

For $0\le t<B/(2sn)$ we have $\Delta(t)\ge B/2$ since $L(t)\ge0$. For $t\ge2$ Fourier positivity gives $L(t)\ge n\ln(\sinh(t)/t)\ge snt$ by the one-site integral of $\phi$ and convexity from zero, using $\ln(\sinh(2)/2)>1/2$. These two cases and (6) prove (1), since $B\le\ln p\le n\ln2$.

## Locating the tilt with equal probabilities

Now use the powers and assume (2). We have

~~~math
                        g\gg(\ln\ln n/\ln n)^3 .
~~~

Indeed truncate the cosine expansion of $\phi$ at a fixed cutoff so the discarded weights sum to less than $s/2$. A point in $\mathcal C$ has real cosine average at least $s/2$ on at least one retained dilation. Each is invertible eventually, so apply the [lower bound for a fixed cosine tail](an-energy-saving-linear-in-the-bit-length-at-a-selected-band.md#a-finite-bound-from-two-tail-probabilities). In particular $B^2/n\to\infty$ and $\ln n=o(B)$.

Again take $D\subseteq\mathcal C$ as above. By the same truncation applied to its mean score, for one fixed-size odd multiplier $k$ we have

~~~math
                   \sum_{i\lt n}|\mathbb E e(kYx^i/p)|\ge sn/2 .
~~~

At least $sn/4$ indices have coefficient of modulus at least $s/4$. Denote this set by $I$ and take $v=2\ln(1/g)$. Write $C_v(I)$ for the [lattice cost on these sites](a-quadratic-gain-for-a-binary-subset-sum-average-at-every-prime.md#gaussian-mass-at-two-widths). The [observation estimate (3)](additive-energy-on-every-large-subset-of-an-exponential-sum-band.md#an-observation-estimate-for-a-large-spectrum) on $kD$ gives

~~~math
       C_v(I)\le B+O((1+R)(1+v)+n e^{-v})=O(B).
~~~

Here $R=o(ng^2)$ and $g\ln(1/g)\to0$. By [submodularity and translation](../2026-12-19/a-common-lift-from-a-single-sparse-binary-count.md#translating-the-mask-before-lifting) the cost on $[0,n)$ is at most $(2n-1)C_v(I)/|I|=O(B)$.

Put $U=e^v=g^{-2}$. Give the uniform law the weights

~~~math
              w(u)=\prod_{i\lt n}\sum_{j\in\mathbb Z}
                         e^{-\pi U^2(ux^i/p-j)^2}.
~~~

The [Gaussian lower mass and second moment estimates](a-quadratic-gain-for-a-binary-subset-sum-average-at-every-prime.md#releasing-precision-on-exactly-the-same-sites) give $\mathbb E w\ge e^{-O(B)}$ and expected distance $O(1/U)$ at each site under the normalized weights. Indeed the second moment proof there permits the full set of sites, with no complementary tilt. Also $\max w\le\exp(O(n e^{-\pi U^2}))=e^{o(B)}$. Thus the ordinary uniform probability of $S\ge3n/4$ is at least $e^{-O(B)}$, by Markov on the weighted deficit $n-S$.

The function $q(t)$ is continuous and strictly increasing since its log odds have derivative equal to the difference of the two conditional score means. We have $q(0)=e^{-B}<1/2$ eventually and $q(t)\to1$ as $t\to\infty$. The solution $t_0$ satisfies $t_0\gg B/n$ by $q(t)\le e^{tn-B}$ for $t\ge0$. Conversely the high-score event just obtained gives

~~~math
         \frac{q(t)}{1-q(t)}\ge\exp((3/4-s)nt-O(B))
                           \qquad(t\ge0),
~~~

so $t_0\ll B/n$.

## The interval of transition and a nearby zero

By (1)–(2), $\Delta(t)\ge c_3 B^2/n$ for every $t\ge0$. For $0\le t\le t_0$ we have

~~~math
  \mathbb P_t(sn\le S\le sn+c_4 B)
       \le\exp(t c_4 B-\Delta(t))\le e^{-c_5 B^2/n}                 \tag{7}
~~~

by taking $c_4>0$ sufficiently small. At $t_0$ the lower half has scores below $sn$, and all but an exponentially small fraction of the upper half have scores above $sn+c_4B$. This proves (3) by $`L''(t_0)=\mathop{\mathrm{Var}}_{t_0}S`$.

For $q(t)\in[1/4,1/2]$, (7) shows that the upper conditional mean exceeds $sn$ by at least $c_4B/2$ eventually. This persists for larger $t$ by monotonicity of that conditional mean. Hence the derivative of the log odds is at least $c_4B/2$ throughout the change from $1/4$ to $3/4$. Its total change is $2\ln 3$, proving the width bound.

Finally, suppose $\mathbb E e^{(t_0+z)S}$ has no zeros in $|z|<r$. Let $f(z)$ be the analytic logarithm of its ratio to its value at zero, with $f(0)=0$. We have $\Re f(z)\le n|z|$ since $|S|\le n$. On a circle of radius $a<r$ the nonnegative function $na-\Re f(a e^{\mathrm i y})$ has mean $na$. Its Fourier coefficient at frequency two has modulus $a^2|f''(0)|/4$ and is bounded by the mean. Letting $a\uparrow r$ proves

~~~math
                        L''(t_0)\le 4n/r .
~~~

Thus there is a zero at distance $O(n/B^2)$ from $t_0$ in the tilt variable. Since $p(n+S(u))$ is a nonnegative integer, exponentiating the tilt divided by $p$ gives the asserted polynomial zero. Its distance from the positive point $e^{t_0/p}$ is $o(t_0/p)$ because $n^2/B^3\to0$.
