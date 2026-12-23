# Averaging Gaussian scales for the growth of every dilate

The [uniform lower bound for every dilate](a-uniform-lower-bound-for-every-dilate-of-ordinary-binary-sums.md#in-one-prime-cycle) has a sharper error. The gain comes from using the **same** Gaussian width in two successive lattice bases. The cost of finding a second summand near the coupled real point can be bounded by the entropy change over a range of widths.

## In the prime cycle

Let $p$ be a sufficiently large $n$-bit prime, $x$ of order at least $n$ and

~~~math
       A=\sum_{i=0}^{n-1}\{0,x^i\},\qquad S=\ln|A|,\qquad
       g(y)=\ln\frac{|A+yA|}{|A|},\qquad \kappa=g(1).
~~~

Assume $S\le10^{-5}n$ and $\kappa\ln(8n)\le cS$ with a sufficiently small absolute $c>0$. As in the linked theorem, there is a nontorsion unit $\theta$ reducing to $x$, with $F=\mathbb Q(\theta)$ of degree $d\ll\kappa$ and $H=\ln M(\theta)\le S/n$. Write $O$ for the ring of integers of $F$, and put $D=d\ln(8n)$, $u=D/S$.

For any $y\ne0$ either $g(y)=S$ or the collisions give a common ratio $\beta\in F^\times$ on lifting to $\theta$. Factor $\beta O=\mathfrak a\mathfrak b^{-1}$ with coprime integral ideals. Using all embeddings of $F$, put

~~~math
    h=\ln N\mathfrak b+\sum_\sigma\ln^+|\sigma\beta|,\qquad
    P=\ln N\mathfrak b+\sum_\sigma\ln(1+|\sigma\beta|).
~~~

In the collision case we have

~~~math
       \boxed{\displaystyle
        g(y)\ge\min(S,P)-C u(h+d)\ge(1-C' u)\min(S,P).}              \tag{1}
~~~

The relative loss in this lower bound is $O(u)$, improving $O(u\ln(e/u))$. For any integer $i\ge0$ with $`(n+i)H+d\ln(2n)<\ln p`$ this gives

~~~math
     g(x^i)\ge \min\left(S,\sum_\sigma\ln(1+|\sigma\theta|^i)\right)
                                      -C u(iH+d).                    \tag{2}
~~~

At a fixed shift the error in (2) tends to zero when $d^2\ln n=o(S)$. The constants are absolute throughout.

## Heat smoothing of a finite distribution

Let $U$ have a finitely supported law in Euclidean $\mathbb R^d$ with support $E$. For an independent standard normal vector $G$ set $`U_t=U+\sqrt t G`$ for $t>0$ and let $`p_t`$ be its density. Use natural logs and differential entropy $\mathsf h$. Put

~~~math
       I(t)=t\,\mathbb E\|\nabla\ln p_t(U_t)\|^2,\qquad
       B(t)=\frac1t\,\mathbb E\,\mathrm{dist}(U_t,E)^2 .
~~~

For $L>1$,

~~~math
 \begin{aligned}
      \int_1^L I(t)\frac{dt}{t}
          &=2\big(\mathsf h(U_L)-\mathsf h(U_1)\big),
      \\ \int_1^L B(t)\frac{dt}{t}
          &\le 2d+\int_1^L I(t)\frac{dt}{t}.
 \end{aligned} \tag{3}
~~~

The first identity follows by integrating the derivative of $`-\int p_t\ln p_t`$, using the heat equation $`\partial_t p_t=\tfrac12\Delta p_t`$ and integration by parts. On compact time intervals away from zero the Gaussian mixture and its derivatives have Gaussian tails, while $`|\ln p_t|`$ grows at most quadratically. The gradient is

~~~math
     \nabla\ln p_t(z)=\frac{\mathbb E(U\mid U_t=z)-z}{t},
                \qquad I(t)\le d
~~~

by conditional Jensen applied to $G$. Also $`\ln p_t(z)+\|z\|^2/(2t)`$ is convex as the log of a positive sum of exponentials of affine functions. In particular for every $z,e\in\mathbb R^d$,

~~~math
     \ln p_t(z+e)\ge\ln p_t(z)
          -\tfrac t2\|\nabla\ln p_t(z)\|^2-\|e\|^2/t .              \tag{4}
~~~

To prove the second estimate of (3), use the velocity field $`v_s=-\tfrac12\nabla\ln p_s`$ on $[\epsilon,t]$ for $`0<\epsilon<t`$. This smooth field is globally Lipschitz in space on the interval. Indeed the derivative of the conditional mean is the conditional covariance divided by $s$ and the input support is bounded. The field has at most linear growth. Its flow starting with law $`p_t`$ and running back to time $\epsilon$ has law $`p_s`$ at each time $s$. To see this, $`\partial_s p_s+\mathop{\mathrm{div}}(p_s v_s)=0`$, so the density at the moving point times the Jacobian determinant is constant.

At time $\epsilon$ the distance to $E$ has $L^2$ norm at most $\sqrt{d\epsilon}$ by the defining Gaussian representation. Hence the triangle inequality along the flow gives

~~~math
     \sqrt{t B(t)}
        \le \sqrt{d\epsilon}+\frac12\int_\epsilon^t\sqrt{I(s)/s}\,ds .
~~~

Let $\epsilon$ decrease to zero. Cauchy–Schwarz with measure $`s^{-1/2}\,ds`$ gives

~~~math
                   B(t)\le \frac1{2\sqrt t}\int_0^t I(s)\frac{ds}{\sqrt s}.
~~~

Integrating in $dt/t$ from $1$ to $L$ and exchanging the integrals gives the second estimate in (3), since the contribution from $`s<1`$ is at most $`\int_0^1 d\,ds/\sqrt s=2d`$. All the estimates apply separately under finitely many conditioning labels and then by averaging, with the support in the distance taken separately for each label.

## The number field estimate

Use the setup of [the number field inequality](a-uniform-lower-bound-for-every-dilate-of-ordinary-binary-sums.md#a-bound-in-the-number-field). Thus $\theta$ is an algebraic unit of degree $d\le n$, $H\le1$, and $A'$ is any finite nonempty subset of $L=\mathbb Z[\theta]$ with

~~~math
             |\sigma z|\le nB_\sigma,\qquad
                      B_\sigma=\max(1,|\sigma\theta|)^n.
~~~

Let $X$ have any law on $A'$. Set $`s=-\ln\max_z\Pr(X=z)`$, $\Delta=nH+D-s$, and write $\mathsf H$ for discrete entropy. For $\beta\in F^\times$ as above put

~~~math
 \mathcal R=\max\left\{\ln N\mathfrak b,
       \ \mathsf H(X\bmod\beta^{-1}L),
       \ \mathsf H(X\bmod\beta L)-\ln|N_{F/\mathbb Q}\beta|\right\}.
~~~

For an integer $J\ge1$ and a real $T>1$ assume

~~~math
                        Jh+d\ln T+4D\le nH.                         \tag{5}
~~~

Then

~~~math
 \boxed{\displaystyle
    \ln |A'+\beta A'|\ge s+\sum_\sigma\ln(1+|\sigma\beta|)
           +\mathcal R-C(\Delta+d)\left(\frac1J+\frac1{\ln T}\right).} \tag{6}
~~~

There is only one scale budget $d\ln T$ for all $J$ neighboring pairs. This allows $\ln T$ to be large even when the ratio has small height.

### The lattices and the entropy range

Take $f$ the minimal polynomial of $\theta$. By [the same Minkowski calculation](a-uniform-lower-bound-for-every-dilate-of-ordinary-binary-sums.md#a-sequence-of-lattices), with $T$ in place of $R^J$, there is $0\ne w\in f'(\theta)\mathfrak b^J$ satisfying

~~~math
    |\sigma w|\le\frac{nB_\sigma}
       {d\max(1,|\sigma\theta|)^d\, T\max(1,|\sigma\beta|)^J}.
~~~

For $0\le j\le J$ use the lattices $`M_j=w\beta^j L\subset L`$. Write $`P_j`$ for the real linear map taking the standard coordinate vectors to the embedding vectors of $`w\beta^j\theta^k`$ for $`0\le k<d`$. The maps satisfy $`\beta P_{j-1}=P_j`$ in the embedding space. Take Lebesgue measure normalized so $O$ has covolume one and put

~~~math
   C_j=X\bmod M_j,\quad l_j=\mathsf H(C_j),\quad m_j=\ln[O:M_j],
                 \qquad Y_j=X+\sqrt t\,P_jG,\quad 1\le t\le T^2.
~~~

Here $G$ is independent of $X$ and standard normal. Under this measure $`P_j`$ multiplies Euclidean volume by $`e^{m_j}`$. Write $`I_j(t),B_j(t)`$ for the quantities in (3) using $`U=P_j^{-1}X`$ separately given each $`C_j`$ and then averaged over the label.

Order the archimedean blocks by increasing $`|\sigma\beta|`$, using one plane per complex pair. Split the measure normalization as a product over the blocks. Let $`q_{j,a}`$ be the conditional differential entropy given $`C_j`$ of the first $a$ blocks of $`Y_j`$, with $`q_{j,0}=0`$ and $b$ the number of blocks. There are common bounds $`p_a`$ with $`p_b\le nH+D`$ and, writing $`E_0=\Delta+d`$,

~~~math
       0\le m_j-l_j\le E_0,\qquad
            p_a-E_0\le q_{j,a}\le p_a .                              \tag{7}
~~~

Indeed the joint density $`f_j`$ of $`C_j,Y_j`$ is at most $`\exp(-s-m_j+d)`$. On any one coset sum the Gaussian translates over the entire lattice in $`P_j^{-1}`$ coordinates, using the upper bound $e^{-s}$ on each input mass. The periodized Gaussian of variance $t\ge1$ is bounded by

~~~math
                \left(\sum_{l\in\mathbb Z} e^{-2\pi^2t l^2}\right)^d
                            \le e^d
~~~

by its Fourier series. Thus $`l_j+q_{j,b}\ge s+m_j-d`$.

For the upper bounds, the variance trace in each real or complex block is at most $`2(nB_\sigma)^2`$. The input is in the indicated box and the $d$ noise columns have moduli at most $`nB_\sigma/d`$ after multiplication by $\sqrt t$. Hence in ordinary Lebesgue measure the entropy bound for a real coordinate is $`\ln(\sqrt{4\pi e}\,nB_\sigma)`$, and for a complex block it is $`\ln(2\pi e(nB_\sigma)^2)`$, by Gaussian maximal entropy. Define $`p_a`$ as the sum of these bounds for the first $a$ blocks with their measure normalization. Each complex block contributes at most $\ln2$ extra from the factor $2$ in the normalized measure, and the total additional term $`-\tfrac12\ln|\mathop{\mathrm{disc}}F|`$ is nonpositive. Hence $`p_b\le nH+D`$. These same bounds control the final blocks even conditional on the earlier ones, after averaging. Since $`l_j\le m_j`$, this proves (7).

Applying (3) with the change of coordinates and (7) gives uniformly in $j$

~~~math
       \int_1^{T^2}\big(I_j(t)+B_j(t)\big)\frac{dt}{t}
              \le 2d+4E_0 .                                          \tag{8}
~~~

Indeed the conditional entropy difference for the heat equation is the change in $`q_{j,b}`$, as the fixed Jacobian cancels. We have $\Delta\ge0$ by adding a fundamental power-basis cell of $L$ to $A'$ in the box of doubled radii, whose normalized volume is at most $e^{nH+D}$.

### The coupling at equal widths

For each $j=1,\ldots,J$ take independent labels $`C_j,C'_{j-1}`$ with the indicated laws. Put

~~~math
        W_j=C_j+\beta C'_{j-1}\bmod M_j,\qquad Z_j=Y_j+\beta Y'_{j-1}.
~~~

Given both labels use the [successive conditional quantile coupling](a-uniform-lower-bound-for-every-dilate-of-ordinary-binary-sums.md#coupling-two-neighbors) of the two real vectors. For block $a$ let $`r_a=|\sigma\beta|`$, $`\omega_a=r_a/(1+r_a)`$, and $`d_a`$ its real dimension. With $`t_{j,a}=q_{j,a}-q_{j,a-1}`$,

~~~math
  \mathsf h(Z_j\mid W_j)\ge
        \sum_a\big(d_a\ln(1+r_a)+(1-\omega_a)t_{j,a}
                                             +\omega_a t_{j-1,a}\big).
                                                                         \tag{9}
~~~

Indeed absorb the orthogonal parts of $\beta$ into the second vector, preserving all block prefix entropies. Conditional on both labels, use one common uniform variable per scalar coordinate for the two respective conditional quantiles given preceding coordinates. Each sum of quantiles is strictly increasing, so earlier sums determine earlier uniform variables. For the two quantile derivatives $v,w>0$ before scalar dilation, use
$`\ln(v+r_a w)\ge\ln(1+r_a)+(1-\omega_a)\ln v+\omega_a\ln w`$.
The change of variables formula and the entropy chain rule give (9) after averaging and retaining just $`W_j`$ as conditioning label. All the scalar conditional densities are positive Gaussian mixtures with fixed positive component variance for each coordinate. The log derivatives of the quantiles are integrable by finite second moments and bounded conditional densities. The same holds for their sum by the displayed inequality and the upper bound using the larger derivative.

Define $`G_j(c,z)`$ by adding the Gaussian densities of $`a+\sqrt t P_jG`$ for **distinct** $a\in A'+\beta A'$ having label $c$ modulo $`M_j`$. Its integral summed over labels is $`|A'+\beta A'|`$. Choose a point $a'$ of the support of $X$ with label $`C'_{j-1}`$ minimizing

~~~math
            \|\delta\|,\qquad \delta=P_{j-1}^{-1}(Y'_{j-1}-a').
~~~

Break ties by any fixed order. Each $a$ contributing to $`f_j(C_j,Y_j+P_j\delta)`$ gives a different output $a+\beta a'$ with label $`W_j`$. The Gaussian kernels at these points have exactly the required displacement since

~~~math
          Z_j-(a+\beta a')=Y_j+P_j\delta-a .
~~~

Using the atom bound gives $`G_j(W_j,Z_j)\ge e^s f_j(C_j,Y_j+P_j\delta)`$. In the coordinates of $`P_j`$ the log density differs from that of the conditional heat mixture by a constant depending only on the label and lattice. Apply (4), using $`\mathbb E\|\delta\|^2/t=B_{j-1}(t)`$, to obtain

~~~math
    \mathbb E\ln G_j(W_j,Z_j)
       \ge s-l_j-q_{j,b}-\tfrac12 I_j(t)-B_{j-1}(t).
~~~

There is no independence assumption on the displacement and the first vector. Nonnegativity of the relative entropy of the output against the normalized $`G_j`$, together with (9), now gives

~~~math
 \begin{aligned}
 \ln|A'+\beta A'|\ge{}&
       s+\sum_\sigma\ln(1+|\sigma\beta|)+\mathsf H(W_j)-l_j
     \\ &+\sum_a\omega_a(t_{j-1,a}-t_{j,a})
                  -\tfrac12 I_j(t)-B_{j-1}(t).
 \end{aligned} \tag{10}
~~~

### Summing over labels and scales

For every $t$ the sum over $j$ of the block difference terms in (10) is at least $`-2E_0`$ by (7) and summation by parts in the increasing weights $`\omega_a`$. Also

~~~math
            \sum_{j=1}^J (\mathsf H(W_j)-l_j)\ge J\mathcal R-E_0 .
~~~

This is [the label estimate](a-uniform-lower-bound-for-every-dilate-of-ordinary-binary-sums.md#the-denominator-and-the-two-residue-entropies) with (7). To recall its terms, the output reveals the second input modulo $\beta^{-1}L$ after division by $\beta$ and the first input modulo $\beta L$. Conditioning further on that input label leaves the independent other label. These give the two residue bounds after using $`l_0-l_J\ge-J\ln|N_{F/\mathbb Q}\beta|-E_0`$.

For the denominator, take $`D_j`$ to be the subgroup of $F$ cut out by the valuations of $\mathfrak a^j$ only at the primes dividing $\mathfrak a$. Then $`M_j\subset D_j`$, $`\beta D_{j-1}=D_j`$ and $`D_j\cap O=\mathfrak a^j`$. Write $`z_j=\mathsf H(X\bmod D_j)`$. The entropy of the output label projected modulo $`D_j`$ is at least $`z_j`$ by independence. Conditional on the projection, additionally revealing $`C_j`$ leaves entropy $`l_{j-1}-z_{j-1}`$, since multiplication by $\beta$ takes the two previous subgroups onto the current ones. Thus the sum is at least $`z_J+l_0-l_J`$. Counting fine labels over a fixed projection gives $`l_J-z_J\le m_J-J\ln N\mathfrak a`$, proving the denominator contribution.

Divide the sum of (10) by $J$ and average over $1\le t\le T^2$ with probability measure $`dt/(2t\ln T)`$. By (8) the last two costs contribute $O((\Delta+d)/\ln T)$. This proves (6).

## Parameters and transfer

Take $X$ uniform on the binary sums $A'$ at $\theta$, so $`s=\ln|A'|`$. Suppose $s\ge100D$ and $nH\le s$, whence $0\le\Delta\le D$. For $h\le s/8$ choose

~~~math
                 J=\left\lfloor\frac{s}{4(h+d)}\right\rfloor,
                           \qquad T=\exp(s/(4d)).
~~~

Then $J\ge1$, $1/J\ll(h+d)/s$ and $`Jh+d\ln T+4D\le s/2+4D\le nH`$, since $nH\ge s-D$. Thus (6) gives

~~~math
  \ln\frac{|A'+\beta A'|}{|A'|}
    \ge \sum_\sigma\ln(1+|\sigma\beta|)+\mathcal R
                            -C(D/s)(h+d).
~~~

For $h>s/8$, the [fiber norm bound and transfer](a-uniform-lower-bound-for-every-dilate-of-ordinary-binary-sums.md#choosing-the-length-and-returning-to-the-prime) give log gain at least $\min(s,h)-D$. Since $P-h\le d\ln2$, in both cases the log gain is at least $`\min(s,P)-C(D/s)(h+d)`$.

The same transfer gives the unit $\theta$ above with $s=S\ge100D$ and $nH\le S$, and identifies the entire partition of pairs for each collision ratio. A collision forces $h\le S+D$, and $P\ge\max(h,d\ln2)$ by the norm formula and $1+r\ge2\sqrt r$. This proves (1).

More generally fix a prime of $O$ above the reduction of $\theta$ to $x$. Any nonzero $\beta\in F$ reducing there to $`y\in\mathbb F_p^\times`$ with $`h+nH+d\ln(2n)<\ln p`$ gives the same partition of pairs. Indeed, for differences $a,b$ of binary readings at $\theta$, if $a+\beta b$ is nonzero the integral ideal $\mathfrak b(a+\beta b)$ has log norm at most $h+nH+d\ln(2n)$. It cannot vanish on reduction. The converse is immediate. Taking $\beta=\theta^i$ yields (2), including the injective case where $g(x^i)=S$.
