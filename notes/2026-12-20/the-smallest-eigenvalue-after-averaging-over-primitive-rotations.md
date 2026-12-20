# The smallest eigenvalue after averaging over primitive rotations

At a multiplier with frequent ordinary collisions, the collision matrix can have a large kernel. Averaging its conjugates by diagonal rotations of **one order** gives a positive definite matrix, with an explicit bound on its smallest eigenvalue. The threshold on the order depends only on the negative log collision probability. The proof uses a weighted version of the collision estimate on complex roots of unity.

## An estimate at every multiplier

Let $p$ be prime, $x\in\mathbb F_p^\times$ and $D$ the difference of two independent uniform binary words of length $n$, indexed from zero. Write $D(x)=\sum_{j<n}D_j x^j$. Use the [ordinary collision matrix](the-mahler-infimum-in-a-matrix-of-ordinary-binary-collisions.md#a-rational-finite-experiment) and set

~~~math
 \begin{aligned}
    w&=\Pr(D(x)=0),\qquad a=-\ln w,\qquad
    K=\mathbb E[D D^{\mathsf T}\mathbf1_{D(x)=0}],
    \\ C_r(i,j)&=\frac1{\varphi(r)}\sum_{\mathop{\mathrm{ord}}(\xi)=r}
                                  \xi^{i-j}\qquad(0\le i,j\lt n).
 \end{aligned}
~~~

Here $\xi$ runs over the primitive complex $r$-th roots. Use $\circ$ for the entrywise matrix product. Thus $K\circ C_r$ is the average of $`U_\xi K U_\xi^*`$ with $U_\xi=\mathop{\mathrm{diag}}(1,\xi,\ldots,\xi^{n-1})$. It is real symmetric. There is no divisibility condition relating $r$ to $p-1$.

**Theorem.** Put $m=\lceil16a\rceil$. If $m\le n/4$, then for every $r\ge m$,

~~~math
 \boxed{\displaystyle
    \lambda_{\min}(K\circ C_r)
                      \gg w^2 m^{-5}\exp(-C m^2/n).}                   \tag{1}
~~~

All constants are absolute. No assumption about the order of $x$ is needed. In particular, if the log number of distinct ordinary binary sums is $o(n)$, then $a=o(n)$ by Cauchy–Schwarz. In that case, uniformly over the displayed orders, the smallest eigenvalue is at least $\exp(-o(n))$. With $L=2^{\lfloor47n/200\rfloor}$ from the matrix test this gives

~~~math
                  \|(I+L(K\circ C_r))^{-1}\|_{\mathrm{op}}
                                         \le 2^{-47n/200+o(n)} .
~~~

This excludes a common direction of exponentially small mean cost under those rotations. It does not provide a lower bound on the last diagonal entry of the inverse using $K$ alone, which is needed in the [unrotated moment test](the-mahler-infimum-in-a-matrix-of-ordinary-binary-collisions.md#the-consecutive-moment-ratio).

## Vector weights on roots of unity

Let $z_0,\ldots,z_{m-1}$ be distinct $r$-th roots of unity and let $u_i$ be real vectors of the same finite dimension, of lengths at least $\rho>0$. Write $B$ for the difference of two independent uniform binary words of length $m$. Define

~~~math
          Y=\mathbb E_b\left\|\sum_{i\lt m} B_i z_i^b u_i\right\|^2 ,
~~~

where $b$ is uniform on the units modulo $r$ and the norm on complex vectors is Hermitian. Then

~~~math
  \boxed{\displaystyle
       \Pr(Y=0)\le e^{-0.229m},\qquad
       \mathbb E\exp(-5rY/\rho^2)\le e^{-0.15m}.}                       \tag{2}
~~~

For rational vector weights the first event is just vanishing at $b=1$, by applying the automorphisms of the cyclotomic field. The average over $b$ is essential for general real weights.

### Factoring the phase average

Pad the positions missing from the full $r$-cycle by zero vectors. For $z_i=e^{2\pi i j_i/r}$ the Gram matrix of the scalar labels under the phase average has entries
$\mathbb E_b\exp(2\pi i b(j_i-j_l)/r)$. It factors by the Chinese remainder theorem. At a prime power $q^e$ exactly dividing $r$, the local average vanishes unless the exponents agree modulo $q^{e-1}$. It is one if they agree modulo $q^e$ and $-1/(q-1)$ otherwise in the same residue class modulo $q^{e-1}$. These formulas follow by subtracting the sum on multiples of $q$ from the sum over all residues.

Consequently with $s=\prod_{q\mid r,\ q\ {\rm prime}}q$ the Gram matrix is an orthogonal sum of $r/s$ identical blocks, each a tensor product over the primes $q\mid s$ of

~~~math
              \frac q{q-1}\left(I_q-\frac1q\mathbf1\mathbf1^{\mathsf T}\right).
~~~

The input differences on distinct blocks are independent. The empty tensor product for $r=1$ is the scalar one.

### Replacing slices by independent copies

Fix a block and let $Y_0$ denote its part of $Y$. At one prime coordinate $q$, apply the square roots of all the other matrix factors to each slice of the vector array with entries $B_i u_i$. Call the resulting independent vectors $X_1,\ldots,X_q$, using one common Euclidean space. The remaining projection gives

~~~math
             Y_0=\frac q{q-1}\sum_{j=1}^q\|X_j-\bar X\|^2,\qquad
                       \bar X=\frac1q\sum_{j=1}^q X_j .
~~~

Write $Z$ for $\mathbb E e^{-tY_0}$ with $t>0$. Put $c=tq/(q-1)$. Completing a square gives

~~~math
      Z=c_0\int \prod_{j=1}^q
                         \mathbb E\exp(-c\|X_j-y\|^2)\,dy ,
~~~

where $c_0$ depends only on $q,c$ and the dimension. Hölder bounds this by the geometric mean of the $q$ values of $Z$ obtained by replacing every slice of weights by the $j$-th slice, for $j=1,\ldots,q$. The bit differences are still independent at every position.

Repeat in every prime coordinate. Once the weights are constant along one coordinate, replacement in another coordinate preserves that property. The final upper bound is the geometric mean over the $s$ positions in the block of the experiment with that single weight vector used at every position. The same inequality holds for the probability of zero by letting $t$ increase to infinity.

With a common nonzero vector $u$, the block value is $`\|u\|^2`$ times the mean squared modulus over the embeddings of the sum of the $s$ bit differences against the complete $s$-cycle. Indeed the tensor Gram matrix above is exactly that of a squarefree cycle. A nonzero sum is an algebraic integer of nonzero integral norm, so the mean squared modulus is at least one. The probability of zero is at most $e^{-0.229s}$ by the [uniform unweighted collision bound](../2026-12-18/a-uniform-collision-bound-for-distinct-roots-of-unity.md).

For the Laplace estimate even the [bound with exponent 0.166](an-ordinary-collision-bound-on-every-complex-cycle.md#any-set-of-distinct-roots-of-unity) gives, with $t=5r/\rho^2$,

~~~math
               Z\le e^{-0.166s}+e^{-5s}\le e^{-0.15s},
~~~

since $1-e^{-0.016s}\ge1-e^{-0.016}>e^{-4.85}$. Zero weights give one in the constant experiment. Taking the geometric means and multiplying over the independent blocks proves (2).

## Conditioning a short interval to return

For a list of $m$ consecutive powers write $w_m$ for its binary collision probability. This is independent of its starting point. More generally any sublist of the $n$ sites has collision probability at least $w$, since convolution with an independent probability measure cannot increase the squared $\ell^2$ norm of a law.

For now allow any positive integer $m\le n/4$ with $w_m\ge e^{-m/16}$. For vectors $u_i$ as above use $z_i=\zeta^i$ for a primitive $r$-th root $\zeta$. If $r\ge m$ then

~~~math
         \mathbb E(Y\mid B(x)=0)\gg \rho^2/m^2 .                       \tag{3}
~~~

Indeed the conditional Laplace transform is at most $e^{-0.15m}/w_m$ by (2). Jensen gives a mean at least $(0.15-1/16)m\rho^2/(5r)$, proving (3) for $r\le8m^3$.

For $r>8m^3$, the local averages above show that each off-diagonal Gram entry has absolute value at most $1/\varphi(b)$ for $b=r/\gcd(r,i-j)>8m^2$. In fact it is zero for nonsquarefree $b$ and has exactly this magnitude otherwise. By $\varphi(b)\ge\sqrt{b/2}$, obtained prime power by prime power, this bound is below $1/(2m)$. Thus $Y\ge \frac12\rho^2\sum_i B_i^2$. The sum has unconditioned law binomial with parameters $m,1/2$. Its probability of being below $m/4$ is at most $e^{-m/8}$ by the usual exponential bound for a fair coin, obtained by $\cosh u\le e^{u^2/2}$. After conditioning this is at most $e^{-m/16}$. This proves (3) also in this range.

## One estimate for all overlapping intervals

Let $v$ be any real unit vector of length $n$. Put

~~~math
      \lambda=v^{\mathsf T}(K\circ C_r)v
          =\mathbb E_\xi\mathbb E_D
               \left[\left|\sum_{j\lt n}\xi^j v_j D_j\right|^2
                                    \mathbf1_{D(x)=0}\right],
~~~

where $\xi$ runs uniformly over primitive $r$-th roots. Set

~~~math
       u_i=(v_{i+h})_{0\le h\le n-m},\qquad
       \rho=\min_{0\le i\lt m}\|u_i\|_2 .
~~~

We claim

~~~math
        \mathbb E(Y\mid B(x)=0)\le\frac{m\lambda}{w_m w},\qquad
                      \rho^2\ll\frac{m^3\lambda}{w_m w}.               \tag{4}
~~~

The second inequality follows from (3), trivially also if $\rho=0$.

For the first, group the starts $h$ by their residue modulo $m$, so intervals within a group are disjoint. At fixed $\xi$, partition the whole word into the intervals in that group and the unused positions. Condition on the modular sum of $D$ in each part. The parts remain conditionally independent, and whether the whole word returns is known. On a return the conditional second moment of the complex sum defining $\lambda$ is at least the sum of its conditional variances on the intervals, using squared absolute value for complex variance.

For each such variance keep only the event that this interval returns and its complement returns. Its probability is at least $w_m w$. On this event the conditional mean in the interval is zero by sign symmetry. Its variance is the conditional second moment of $\sum_{i<m}\xi^i v_{i+h} B_i$ given $B(x)=0$, because the additional factor $\xi^h$ has modulus one. Hence the sum of these second moments over one group, averaged over $\xi$, is at most $\lambda/(w_m w)$. Summing over the $m$ groups proves (4).

## Recovering the two ends

A unit vector might have very little mass in the interval attaining $\rho$. To bound that loss, take any positive stride $s$ satisfying $ms\le n/2$. Let $c_j$ be the collision probability on the first $j$ sites of that stride, with $c_0=1$. Assume $c_m\ge e^{-m/16}$. Some $0\le\ell<m$ satisfies

~~~math
                     c_{\ell+1}/c_\ell\ge e^{-1/16}
~~~

by telescoping. The same ratio applies to any translated progression of this length. Given a return on that progression, each end digit of the difference is nonzero with probability $1-c_\ell/(2c_{\ell+1})>1/3$, by deleting that digit. We use either end separately.

For each progression contained in the word, we can bound either end using the other sites. At the left end we obtain

~~~math
      |v_j|\le \sqrt{\frac{3\lambda}{w c_m}}+
                            \sum_{b=1}^{\ell}|v_{j+bs}|.              \tag{5}
~~~

At the right end use steps $-s$. To see this, require a return on the progression with the indicated end nonzero and an independent return on its complement. This event has probability at least $w c_m/3$ since $c_{\ell+1}\ge c_m$. The complement has mean zero by symmetry. On the progression the absolute value of the complex sum is at least the positive part of $|v_j|-\sum_{b=1}^{\ell}|v_{j+bs}|$, as each phase has modulus one. Its squared contribution proves (5).

Fix $i$ attaining $\rho$. On $[i,i+n-m]$ the norm of $v$ is $\rho$. At each of the at most $m-1$ missing positions to the left, the forward progression in (5) fits without reaching the missing positions to the right, by $ms\le n/2$ and $m\le n/4$. The same holds with the two ends exchanged.

On the left apply (5) moving outwards within each residue class modulo $s$. The contribution of the central interval is at most $`\sqrt m\,\rho`$ at any step by Cauchy–Schwarz. Thus each new absolute value is at most $`\sqrt{3\lambda/(w c_m)}+\sqrt m\,\rho`$ plus the running sum of the earlier absolute values in that class on the left. There are at most $\lceil m/s\rceil$ steps per class. The same bound on the right yields

~~~math
  1\ll m 2^{m/s}\left(\rho+\sqrt{\lambda/(w c_m)}\right).
~~~

Together with (4) this proves the more general bound

~~~math
     \boxed{\displaystyle
        \lambda_{\min}(K\circ C_r)
          \gg w\min(w_m,c_m)\,m^{-5}4^{-m/s}}
                   \qquad(r\ge m).                                    \tag{6}
~~~

Here $m\le n/4$, $ms\le n/2$ and $\min(w_m,c_m)\ge e^{-m/16}$. To obtain (1) set $m=\lceil16a\rceil$ and $s=\lfloor n/(2m)\rfloor\ge n/(4m)$. Both sublist probabilities are at least $w$.

There is a fixed-prefix consequence of (6). If $w_m\ge e^{-m/16}$ for just one $m$, take $s=1$. For **every** longer width $n\ge4m$ and every order $r\ge m$ the conditional matrix $(K/w)\circ C_r$ then has smallest eigenvalue at least $`c\, e^{-m/16}m^{-5}4^{-m}`$ for an absolute $c>0$, independent of that longer width.

## A restriction on common roots

There is a direct algebraic consequence of the weighted estimate, with a smaller order threshold. Suppose $\gamma\ne0$ is complex and every returning binary difference of length $n$ vanishes at each $\gamma\xi$ for all primitive $r$-th roots $\xi$. Then

~~~math
                        a\ge 0.229\min(n,r).
~~~

Indeed for $r\ge n$ take the real and imaginary parts of $\gamma^j$ as the two coordinates of $u_j$. Vanishing for all $\xi$ implies vanishing for the separate real and imaginary coefficient words at every $\xi$, by using conjugation and the root $\bar\xi$. Apply (2). For $r<n$ first expose the bits off the first $r$ positions. The required vector of evaluations of the remaining difference word must equal a specified vector. Its probability is maximized at zero since it is the difference of two independent identically distributed vectors, by Cauchy–Schwarz. Apply (2) on the first $r$ positions.

Thus a small collision exponent rules out a full primitive rotation family of common roots even when $\varphi(r)$ is much smaller than $r$. This argument uses neither the degree of $\gamma$ nor any independence of its field from the cyclotomic field.
