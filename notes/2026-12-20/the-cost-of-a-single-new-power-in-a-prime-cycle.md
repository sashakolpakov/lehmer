# The cost of a single new power in a prime cycle

Use a retained input in the [first crossing test](one-block-at-the-first-crossing-of-an-ordinary-digit-count.md#the-finite-question), with $T=w/k$, $b=2^{k^5}$. Let $`\|t\|`$ be distance to the nearest integer. Define

~~~math
   L_j=\frac1p\sum_{a\bmod p}
              \exp\left(-b\sum_{i\lt j}\|a x^i/p\|\right),\qquad
   Q_j=\frac1p\sum_{a\bmod p}\prod_{i\lt j}\cos^{2b}(\pi a x^i/p).
~~~

The second number is the collision probability for the total of $b$ independent fair binary words of length $j$, by character orthogonality. The two tests use only the first $w+1$ powers at the given input.

## The estimates

For either $U=L$ or $U=Q$, put $r=1$ or $2$ respectively, and $g=\ln(U_w/U_{w+1})$. Write $H$ for the log Mahler measure of the [unit recovered at this input](one-block-at-the-first-crossing-of-an-ordinary-digit-count.md#recovering-the-polynomial-from-the-counts). Uniformly for sufficiently large $T$,

~~~math
   \boxed{\displaystyle
     \max\left(H,\frac{\ln 2}{rT}\right)-e^{-k^2}
                  \le g\le H+\frac C{\ln T}.}                         \tag{1}
~~~

Here $C$ is absolute. In particular the unconditional bound on the fractional decrease is of order at least $1/T$.

For **either** test the existence of constants $c>0,T_0$ such that

~~~math
                  U_{w+1}\le e^{-c}U_w
                        \qquad(T\ge T_0)                              \tag{2}
~~~

on all retained inputs is equivalent to uniform exponential growth of ordinary binary sums. Indeed a positive infimum of $H$ gives (2). If that infimum is zero, the [prime construction](one-block-at-the-first-crossing-of-an-ordinary-digit-count.md#realizing-the-first-crossing-at-primes) gives a single sequence with $T\to\infty$ and $H\to0$, violating (2) for both tests. No uniform $c$ is established here.

## A concave log cost for the integral

Take any nontorsion algebraic unit of degree $k$, with power columns $v_i$ starting at one. For $j\ge k$ set

~~~math
 I_r(j)=\int_{\mathbb R^k}\exp\left(-\sum_{i\lt j}|v_i^{\mathsf T}y|^r\right)dy,
 \qquad D_r(j)=\ln\frac{I_r(k)}{I_r(j)}.
~~~

The increments of $D_r$ are nonnegative and nonincreasing for both $r=1,2$.

Here is a direct argument. Under any probability density proportional to $\exp(-\sum c_i |v_i^{\mathsf T}y|^r)$ with nonnegative coefficients and spanning positive part, the costs $|u^{\mathsf T}y|^r,|v^{\mathsf T}y|^r$ have nonnegative covariance. For $r=2$ this follows by the Gaussian fourth moment. For $r=1$ take two independent copies $y+z,y-z$ and integrate the product of the differences of the two costs. Its expectation is twice the covariance. The density factors up to normalization are

~~~math
     \min\left(e^{-2c_i|v_i^{\mathsf T}y|},
               e^{-2c_i|v_i^{\mathsf T}z|}\right).
~~~

Each minimum is an integral over $t\in[0,1]$ of the same indicator in $y$ and in $z$ multiplied together, by testing whether each exponential exceeds $t$. Each difference is of the same separated form since

~~~math
 |a+b'|-|a-b'|
       =2\int_0^\infty
           (\mathop{\rm sgn}a)\mathbf1_{|a|>t}
           (\mathop{\rm sgn}b')\mathbf1_{|b'|>t}\,dt.
~~~

Apply this with $a=u^{\mathsf T}y,b'=u^{\mathsf T}z$ and likewise for $v$. Expanding gives an integral of squares. Absolute integrability follows by replacing the two signs in each pair by their absolute values, since the corresponding integrals are still bounded by linear functions and the density has exponential tails.

Consequently the logarithm of the integral has nonnegative mixed second derivatives in the two extra weights. Integrate over the unit square in the weights of the two endpoints of $[0,j+1]$, keeping $[1,j]$ at weight one. Translating all sites preserves the integral by unimodularity, giving $I_r(j+2)I_r(j)\ge I_r(j+1)^2$. This proves concavity of the cost.

Cauchy–Schwarz applied to the two halves of length $j$ yields $I_r(2j)\le2^{-k/r}I_r(j)$ by scaling. Thus

~~~math
           D_r(j+1)-D_r(j)\ge\frac{k\ln2}{rj}.                        \tag{3}
~~~

This argument avoids any assumption of log-concavity for the volumes of sums of segments.

## Matching the volume and the slope

Write $Z(j)$ for the sum of the absolute maximal minors of the first $j$ columns. For $r=1$ we have the dimension-uniform comparison

~~~math
                    |\ln Z(j)-D_1(j)|\le 2k.                          \tag{4}
~~~

Apply the [Lewis change of coordinates](long-gaps-from-lifts-in-lewis-coordinates.md#changing-the-metric) to the columns. It leaves $Z(j)I_1(j)$ invariant. Write the transformed columns as $\omega_i u_i$ where $`\|u_i\|_2=1`$, $\sum_i\omega_i u_i u_i^{\mathsf T}=I_k$, and $\sum_i\omega_i=k$.

In these coordinates the volume lies between one and $k^k/k!\le e^k$. Indeed each $|\det u_B|$ for a set of $k$ columns is between its square and one, and the sum of the squares weighted by $\prod_{i\in B}\omega_i$ is one by Cauchy–Binet. These weighted squares give a probability law with inclusion probabilities $\omega_i$, by differentiating the determinant in each weight. Hence $\sum_i\omega_i|u_i^{\mathsf T}y|$ is the average over this law of $\sum_{i\in B}|u_i^{\mathsf T}y|$. Jensen bounds the transformed integral above by

~~~math
        2^k\,\mathbb E\,|\det u_B|^{-1}
             =2^k \sum_{|B|=k}|\det u_B|\prod_{i\in B}\omega_i
             \le 2^k e^k .
~~~

It is at least $2^ke^{-k}$ by integration on $[-1,1]^k$, since the exponent cost is at most $`\sqrt k\|y\|_2`$. As $I_1(k)=2^k$ in the original coordinates, this proves (4).

For $r=2$ the Gaussian integral gives $D_2(j)=\tfrac12\ln\det\sum_{i<j}v_iv_i^{\mathsf T}$. Thus

~~~math
                  D_2(j)\le\ln Z(j)\le D_2(j)+\tfrac12\ln\binom jk
                                                                         \tag{5}
~~~

by Cauchy–Binet and Cauchy–Schwarz. For a fixed unit, $\ln Z(j)/j\to H$ by the [embedding and shift bounds](the-exact-abel-threshold-at-a-fixed-number-of-positions-per-dimension.md#the-slope-at-infinity). The limit holds also between multiples of $k$ by monotonicity. Both concave costs therefore have every increment at least $H$.

At the first crossing $\ln Z(w)=O(w)$. Put $a=\lfloor w/2\rfloor$. By the [Gram increment estimate (8)](the-volume-gained-by-appending-a-short-block-of-powers.md#bounding-both-parameters-by-one-gram-increment), $D_2(w)-D_2(a)\le(w-a)(H+O(1/\ln T))$. Equations (4) and (5) cost only $O(k\ln T)$ in this difference. Concavity then gives for either cost

~~~math
           D_r(w+1)-D_r(w)\le\frac{D_r(w)-D_r(a)}{w-a}
                                  \le H+O(1/\ln T).                   \tag{6}
~~~

## Relative error on the prime cycle

We prove for $j=w,w+1$ that

~~~math
    L_j=b^{-k} I_1(j)(1+O(e^{-2k^2})),\qquad
    Q_j=(\pi\sqrt b)^{-k} I_2(j)(1+O(e^{-2k^2})).                     \tag{7}
~~~

Put $`R=\sum_{i<j}\|v_i\|_1\le\exp(O(k^4))`$ by the monic division bound in the [counting argument](one-block-at-the-first-crossing-of-an-ordinary-digit-count.md#counting-at-the-two-widths). In particular $R=b^{o(1)}$. On the unit $k$-torus let

~~~math
 f(y)=\exp\left(-b\sum_{i\lt j}\|v_i^{\mathsf T}y\|\right),
 \qquad f_2(y)=\prod_{i\lt j}\cos^{2b}(\pi v_i^{\mathsf T}y).
~~~

Sample at $y=(a/p)(1,x,\ldots,x^{k-1})$ modulo one. The averages are $L_j,Q_j$ by $P(x)=0$. On every trigonometric polynomial of degree at most $b^3$ in each variable this sampling is exactly Haar integration. Indeed a surviving nonconstant frequency would contradict injectivity at cap $b^3$ on the first $k$ positions. This applies directly to $f_2$ since its coordinate degrees are at most $b R$.

For $f$, convolve with a product of $k$ probability kernels. In one coordinate take

~~~math
       K(t)=c\left|\frac{\sin(\pi b^2t)}
                             {b^2\sin(\pi t)}\right|^{20k}
~~~

with $c$ chosen for integral one. Its degree is at most $10k b^2\lt b^3$. On $|t|\le 1/(10kb^2)$ the power is bounded below by an absolute constant, by $\sin u/u\ge1-u^2/6$ there. Hence $c=O(kb^2)$. On $`\|t\|\ge b^{-3/2}`$ the ratio in absolute value is at most $1/(2\sqrt b)$. Thus the probability of any bad coordinate is at most $b^{-8k}$ for large $k$. On all other shifts the log of $f$ changes by at most $b R b^{-3/2}\le b^{-1/3}$. Since $0\le f\le1$, convolution changes $f(y)$ by $O(b^{-1/3})f(y)+O(b^{-8k})$ uniformly. Its sampled mean equals the Haar integral of $f$. This integral is at least $b^{-2k}$ for large $k$ by restricting every coordinate to $[-1/(bR),1/(bR)]$. We therefore have relative error $O(b^{-1/3})$.

It remains to evaluate the two Haar integrals on the centered unit cube. For $f$ restrict to $`\|y\|_\infty\le b^{-2/3}`$. The first $k$ factors bound the discarded part by $e^{-b^{1/3}}$, and on the small cube all linear forms have magnitude below $1/2$. Substitution $z=by$ yields the first integral in (7) after extension to $\mathbb R^k$. The extension before multiplication by $b^{-k}$ costs at most $2^k k e^{-b^{1/3}}$ using the initial basis.

For $f_2$ restrict to $`\|y\|_\infty\le b^{-2/5}`$. The first $k$ factors bound the discarded part by $e^{-c_1 b^{1/5}}$ for an absolute $c_1>0$, using $`|\cos(\pi t)|\le e^{-2\|t\|^2}`$. On the small cube,

~~~math
         \ln f_2(y)=-\pi^2 b\sum_{i\lt j}|v_i^{\mathsf T}y|^2
                           +O\left(b(Rb^{-2/5})^4\right).
~~~

The error is at most $b^{-1/2}$ for large $k$. Substitute $`z=\pi\sqrt b\,y`$ and extend using the Gaussian tail on the initial basis. The extension before the scale factor costs $O(k\pi^{k/2}e^{-c_2 b^{1/5}})$ for an absolute $c_2>0$. Both scaled main terms are at least $b^{-2k}$ for large $k$, by integrating the unscaled densities on $[-1/R,1/R]^k$. All the errors are thus within (7).

Taking ratios in (7) and using (3), (6) and the limiting slope proves (1). The estimate compares consecutive widths with an absolute error on the logarithm that tends to zero even before division by the dimension.
