# The order of the neutral volume deficit for Salem units

For a Salem number, keep any nonempty subset of the rows at a common stride. The log volume lost in the neutral coordinates is of order the neutral dimension times the **square** of the log measure per retained bit. The constants are uniform over the row patterns. Thus doubling the number of rows has a matching upper and lower estimate for the extra growth beyond the two endpoints, the lattice index and the change in neutral scale.

The lower bound on the attained volume uses one free bit in each block. We choose the bit least expensive in a prescribed direction. Gaps between the free sites remain short enough to fill an interval at the contracting endpoint.

## The estimates

Let $\alpha>1$ be a Salem number of degree $d$, put $H=\ln\alpha$ and $b=d-2$. Take an integer $q\ge1$ with $qH\le1/100$. Set $\theta=\alpha^q$ and use any nonempty set $`I\subseteq\{0,\ldots,q-1\}`$, of size $k$. Write

~~~math
  \mathcal D_I=\sum_{i\in I}\{0,\alpha^i\},\qquad
  A_m(I)=\sum_{j=0}^{m-1}\theta^j\mathcal D_I,\qquad
  L_I=\sum_{i\in I}\alpha^i\mathbb Z[\theta],\qquad t_I=\frac{qH}k.
~~~

We have $\mathbb Q(\alpha)=\mathbb Q(\theta)$ since the only conjugate of $\alpha$ with $q$-th power $\theta$ is $\alpha$. Hence the log measure of $\theta$ is $qH$ and the [volume limit](a-volume-limit-for-binary-sums-with-neutral-conjugates.md#the-counting-theorem) applies. Write $`K_I`$ for its visible neutral body, using ordinary real and imaginary coordinates and the same choice of embeddings for every row. Put $`W_I=K_I/k`$ to normalize **per bit**.

Let $`\xi_1,\ldots,\xi_{b/2}`$ be independent uniform points on the unit circle. Define the convex body $J$ in $\mathbb C^{b/2}$ by its support function

~~~math
               h_J(v)=\tfrac12\mathbb E
                  \left|\mathop{\mathrm{Re}}\sum_i\bar v_i\xi_i\right|,
            \qquad D_I=\ln\frac{|J|}{|W_I|}.
~~~

Here $`|\,\cdot\,|`$ on a body is its real volume. We will verify that $J$ is the limiting convex hull of the normalized readings for every row pattern.

**Theorem.** Uniformly in $q,I$ for all sufficiently large $d$, with an absolute $C$,

~~~math
      \boxed{\displaystyle
         \frac3\pi b t_I^2-O(1)\ \le\ D_I\ \le\ C b t_I^2 .}        \tag{1}
~~~

For $I\subseteq I'$ with $`k'=|I'|`$,

~~~math
              D_{I'}\le \frac{k}{k'}D_I .                            \tag{2}
~~~

Consequently the following excess has order $`b t_I^2`$ whenever $k'\ge2k$. With $`P_\pm(I)=\sum_{i\in I}\alpha^{\pm i}`$ we have

~~~math
 \boxed{\begin{aligned}
     \lim_{m\to\infty}\ln\frac{|A_m(I')|}{|A_m(I)|}
     &-\ln[L_{I'}:L_I]
       -\ln\frac{P_+(I')P_-(I')}{P_+(I)P_-(I)}
       -b\ln\frac{k'}k
     \\ &= D_I-D_{I'}\in
        \left[\left(1-\frac{k}{k'}\right)D_I,\ D_I\right].
 \end{aligned}}                                                       \tag{3}
~~~

For example, for $`I=\{0\}`$ and $`I'=\{0,1\}`$ the lower bound on this excess is $3b(qH)^2/(2\pi)-O(1)$ and the upper bound is $Cb(qH)^2$. The limits in length are at a fixed unit and stride. For the full list of $q$ rows, $`W_I`$ is the ordinary visible body at $\alpha$, by grouping words into blocks of length $q$ and using the full-volume conclusion of the volume limit. These estimates alone allow $H$ to tend to zero.

## The row comparison

Write $`e^{\mathrm i\omega_i}`$ for the neutral conjugates of $\alpha$, one per plane. These phases are multiplicatively independent. Indeed send any one of them to $\alpha$ by a field automorphism of the splitting field. Its inverse is absent from the chosen list, so every other image stays neutral. Taking moduli of any multiplicative relation kills the selected exponent. Thus along every arithmetic progression of positive step the vectors of neutral powers are equidistributed on the full product of circles, by geometric summation on characters.

For a unit vector $v$ and integer $j$ set

~~~math
       X_j(v)=\mathop{\mathrm{Re}}\sum_i\bar v_i\xi_i e^{\mathrm i j\omega_i},
                    \qquad r_*=\frac1{2\sqrt\pi}.
~~~

Choosing bits separately to maximize a projection gives the limiting support per bit $`\mathbb E(X_0(v))_+=h_J(v)`$ by equidistribution. The limit is uniform on unit directions by the common Lipschitz bound at fixed $d$. Every point of the limiting body can be approximated by actual readings at all large lengths. Indeed round each coefficient of a point of the finite normalized convex hull to an independent bit with that mean, at expected squared error at most $b/(8km)$. In particular $`W_I\subseteq J`$. The [sharp Steinhaus inequality of Sawa](https://doi.org/10.4064/sm-81-1-107-126) gives

~~~math
       h_J(v)=\frac1\pi\mathbb E\left|\sum_i\bar v_i\xi_i\right|
                    \ge r_*                                                     \tag{4}
~~~

by rotational invariance, since the expected modulus is at least $\sqrt\pi/2$.

The [visibility inclusion](a-strict-two-row-limit-from-one-neutral-plane.md#two-neutral-bodies) gives $`K_{I'}\supset K_I+(k'-k)J`$. On a visible subsequence for the original rows, fix a single choice on the new rows approximating their desired displacement. The union of contracting cylinders of the old rows is translated into the new one, since the new tail attractor contains the old one. This keeps positive volume. Divide by $k'$ and use Brunn–Minkowski to obtain

~~~math
       e^{-D_{I'}/b}\ge \frac{k}{k'}e^{-D_I/b}+1-\frac{k}{k'}
                        \ge \exp\left(-\frac{kD_I}{k'b}\right).
~~~

This proves (2). The contracting and reversed expanding attractors for $I$ are intervals of lengths $`P_-(I)/(1-e^{-qH})`$ and $`P_+(I)/(1-e^{-qH})`$, respectively. Indeed each individual row contributes such an interval with its own weight since $e^{-qH}\ge1/2$, and the row choices are independent. Taking the ratio in the volume limit proves (3).

## The entropy side of the deficit

Write $`\mathop{\mathrm{vrad}}(C)=(|C|/|B_2^b|)^{1/b}`$ for volume radius, with $`B_2^b`$ the Euclidean unit ball. The spherical calculation in the [neutral boundary estimate (3)](the-volume-lost-at-the-neutral-boundary-of-binary-sums.md#an-upper-bound-on-the-region-containing-almost-all-readings) gives

~~~math
       \mathop{\mathrm{vrad}}(J)\le r_*(1+O(1/b)),\qquad
       \mathop{\mathrm{vrad}}(W_I)
           \le r_*\left(1-\frac{3t_I^2}{\pi}+O(1/b)\right).          \tag{5}
~~~

To check the second application, any visible target needs at least a constant times $e^{mqH}$ words on its subsequence at each fixed tolerance. Each contracting cylinder has volume $e^{-mqH}$ times the volume of the full contracting attractor. Counting binary assignments to the $km$ individual sites only increases the count. Exponential weighting in direction $v$, dividing by $km$ and sending the tolerance to zero, yields for every $\lambda>0$

~~~math
   \sqrt2\, h_{W_I}(v)
       \le\frac{\mathbb E\ln(2\cosh(\lambda\sqrt2 X_0(v)/2))-t_I}
                    {\lambda}.
~~~

The uncentered bit sum has the same bound since $`\mathbb E X_0(v)=0`$. The $\sqrt2$ simply restores the scaling of that spherical calculation. Averaging in $v$ and optimizing $\lambda$ gives (5), while for $J$ one averages (4)'s first expression. Together with (4) this proves the lower bound in (1), using $-\ln(1-x)\ge x$ for $`x<1`$.

## Free positions at the contracting endpoint

Set

~~~math
   L=\left\lfloor\frac{\ln2}{2qH}\right\rfloor,\qquad
   \mathcal T=\{qj+i:0\le j\lt L,\ i\in I\},\qquad N=kL .
~~~

Thus $N\ge34$ and $`N\asymp 1/t_I`$ with absolute constants. For every unit $v$ we claim

~~~math
        h_{W_I}(v)\ge h_J(v)
             -\frac1N\mathbb E\min_{j\in\mathcal T}|X_j(v)| .       \tag{6}
~~~

Divide the original powers of $\alpha$ into consecutive blocks of $qL$ exponents, using the positions of $\mathcal T$ translated into each block. Choose every bit maximizing the projection on $v$, except for one free bit per block at a position minimizing the absolute scalar projection. The free indices $`f_1,f_2,\ldots`$ have gaps at most $2qL$. Hence $`\alpha^{-f_{i+1}}\ge\alpha^{-f_i}/2`$. The subsums of this sequence of positive weights fill an interval of positive length. Indeed each weight is at most the sum of the following ones, so choosing whether to include it keeps any target in the appropriate remaining interval.

The contracting readings of these infinite words therefore contain a translate of that interval. At every whole number of blocks it lies in the union of the corresponding prefix cylinders. Uniformly over the free bits the projection loss per bit is at most the block average of the minima divided by $N$. Equidistribution at step $qL$ gives the expectation in (6), since the minimum is a continuous function of the starting phases. If (6) failed, all these normalized prefixes would eventually lie in a fixed compact region separated from $`W_I`$. Their union of contracting cylinders would have volume tending to zero by [the compact-set test (4)](a-volume-limit-for-binary-sums-with-neutral-conjugates.md#reaching-a-displacement-at-ordinary-lengths), a contradiction.

The crude bound on the expectation in (6) is one by the second moment. Thus $`h_{W_I}(v)\ge r_*-1/N`$ in all unit directions. For the sharper volume estimate we prove that for all sufficiently large $d$ there is a set of unit directions $u$ of spherical probability at least $1/2$ such that

~~~math
     \sup_{\substack{\|v\|=1\\ \|v-u\|\le4/\sqrt N}}
                \mathbb E\min_{j\in\mathcal T}|X_j(v)|\ll 1/N .       \tag{7}
~~~

The neighborhood in this statement permits passage from a support estimate to a radial estimate.

## Typical directions and every nearby direction

We use $1/H\le(\ln d)^4$ for large $d$ by the [degree estimate (2)](../2026-12-21/a-radial-saving-in-the-powered-discriminant-bound.md#keeping-the-radial-contribution). In particular $N\le qL\le 1/H$ and $bH^2\to\infty$. For all $1\le s\le qL$,

~~~math
       \left|\frac2b\sum_i\cos(s\omega_i)\right|
                    \ll\sqrt{\frac{s\ln d}{d}}+\frac1d.              \tag{8}
~~~

Indeed the [folded coefficient estimate](a-uniform-neutral-gain-on-two-adjacent-binary-rows.md#the-coefficient-bound) for the minimal polynomial of $\alpha$ gives
$`\sum_{s\ge1}\rho^s|\sum_z w(z)^s|^2/s\le3d\ln(2d)`$
with $\rho=1-1/d$ and $`w(z)=z/\max(1,|z|)^2`$ over all roots. Here $\rho^s$ stays bounded below and the two nonneutral terms are bounded by one each, proving (8).

For uniform $u$ on the sphere and coefficients $`|a_i|\le1`$ the variable $`\sum_i a_i |u_i|^2`$ has mean $`(2/b)\sum_i a_i`$ and variance $O(1/b)$. Also $`\mathbb E\sum_i|u_i|^4=O(1/b)`$. These follow from the real sphere fourth moments, $3/(b(b+2))$ on a repeated coordinate and $1/(b(b+2))$ for two different squared coordinates, obtained by rotation and summing the squares. By (8), Chebyshev and a union bound, with probability tending to one,

~~~math
     \max_i |u_i|\le N^{-8},\qquad
      \left|\sum_i |u_i|^2\cos(s\omega_i)\right|
               \le 1/(4N)\quad(1\le s\le qL).                        \tag{9}
~~~

Indeed the exceptional probability is $O((N^{32}+qL N^2)/b)$, and the means in (8) are $o(1/N)$.

Fix such a $u$ and a unit $v$ in (7). Retain only the coordinates where $`|v_i|\le2N^{-8}`$, calling the resulting vector $v'$ with zeros elsewhere. We have

~~~math
          \|v'-u\|\le4/\sqrt N,\qquad \|v-v'\|\le8/\sqrt N
~~~

because on the omitted coordinates $`|u_i|\le|v_i-u_i|`$. Take any $`s_0=\lfloor N/4096\rfloor`$ distinct indices from $\mathcal T$, forming a set $P$. We assume $N\ge8192$ since otherwise the crude bound proves (7) with an absolute constant. The random vector $`(X_j(v'))_{j\in P}`$ has covariance matrix $\Sigma$ satisfying

~~~math
                           \tfrac14 I\le\Sigma\le I .                \tag{10}
~~~

In fact for any real coefficients $`c_j`$ on $P$ the variance of the linear combination at $u$ is
$`\tfrac12\sum_i |u_i|^2|\sum_{j\in P}c_j e^{\mathrm i j\omega_i}|^2`$.
By (9) it lies between $`3\|c\|^2/8`$ and $`5\|c\|^2/8`$ using the row sums of the off-diagonal entries. Replacing $u$ by $v'$ changes its square root by at most $`\sqrt{s_0/2}\|v'-u\|\|c\|\le\|c\|/16`$, which gives (10).

## The minimum after a Gaussian comparison

Condition on the phases in the omitted coordinates, writing $`Y=(X_j(v-v'))_{j\in P}`$. The remaining vector is a sum of independent centered vectors indexed by the retained coordinates $i$, of norm at most $`\sqrt{s_0}|v'_i|`$. For $`f(x)=\min_{j\in P}|x_j|`$ and a centered normal vector $Z$ of covariance $\Sigma$, independent of $Y$, we have uniformly in $Y$

~~~math
    \left|\mathbb E\big[f((X_j(v'))_{j\in P}+Y)\mid Y\big]
                        -\mathbb E[f(Z+Y)\mid Y]\right|\ll N^{-3/2}. \tag{11}
~~~

Here are details of the comparison. Smooth the 1-Lipschitz function by adding an independent standard normal vector scaled by $\epsilon=N^{-2}$. The error is at most $`\epsilon\sqrt{s_0}`$ and the third directional derivative in each unit direction is bounded by $C\epsilon^{-2}$. For the latter, integrate first along that direction, subtract the value at zero displacement on that line and use the integrable absolute third derivative of the one-dimensional Gaussian density weighted by the absolute displacement. Replace each independent summand successively by a centered Gaussian with its own covariance. The first two Taylor terms after the constant match. The sums of the third absolute moments for both lists are at most

~~~math
           C s_0^{3/2}\sum_i|v'_i|^3\le 2C s_0^{3/2}N^{-8}.
~~~

For the Gaussian bound use that its fourth norm moment is at most three times the square of its covariance trace. Thus the replacement costs $`O(\epsilon^{-2}s_0^{3/2}N^{-8})=O(N^{-5/2})`$, proving (11).

By (10) write $Z=G/2+Z'$ with $G$ standard normal and all of $G,Z',Y$ independent. With probability $`1-O(s_0^{-2})`$ we have $`\|Z'+Y\|\le4\sqrt{s_0}`$. Indeed $`\|Z'\|`$ is dominated by the norm of a standard Gaussian, with tail at $`2\sqrt{s_0}`$ exponentially small by its squared-norm exponential moment. Also

~~~math
          \mathbb E\|Y\|^4\ll s_0^2\|v-v'\|^4\ll1
~~~

by Cauchy–Schwarz and the expansion of each scalar fourth moment of a sum of independent centered bounded variables.

On this event at least half the coordinates of $Z'+Y$ have absolute value at most six. Conditional on these shifts, for $`0<t\le1`$ the probability that every coordinate of $Z+Y$ has modulus above $t$ is at most $`\exp(-c s_0 t)`$ by independence and the positive minimum Gaussian density on a fixed interval. Integrating to one costs $`O(1/s_0)`$ for the expectation of $f$, including the exceptional probability. The tail above one also costs $`O(1/s_0)`$ by Cauchy–Schwarz, since the second moment of $f$ is bounded by that of any one coordinate. Equation (11) proves (7) by restricting the minimum to the selected indices.

## From support to volume

For each $u$ in (9), the radial extent of $`W_I`$ in direction $u$ is at least

~~~math
                           r_*\exp(-C/N^2).                           \tag{12}
~~~

For unit normals $v$ within $4/\sqrt N$ of $u$, equations (4), (6) and (7) give $`h_{W_I}(v)\ge r_*-O(N^{-2})`$. For the other normals we have $\langle u,v\rangle\le1-8/N$, so $`r_*\langle u,v\rangle\le r_*-1/N\le h_{W_I}(v)`$. The global bound $`h_{W_I}\ge r_*-1/N\ge r_*/2`$ lets us convert the nearby additive loss to (12) with an absolute constant. The point in (12) thus satisfies every supporting inequality.

Integrating radial powers over the sphere, using at least half the directions, gives $`\mathop{\mathrm{vrad}}(W_I)\ge r_*\,2^{-1/b}\exp(-C/N^2)`$. Comparison with (5) proves $`D_I\le O(1)+O(b/N^2)\ll b t_I^2`$ since $bH^2\to\infty$. This finishes (1).
