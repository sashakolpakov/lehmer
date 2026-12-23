# The lattice cost above the fitted measure

Let $F$ be monic integral with unit constant term and positive log Mahler measure $`H_F`$. At width $L$ put $`b=S_F(L)/L`$, where $`S_F(L)`$ is the natural log of the number of binary remainders modulo $F$. As in the [estimate on the minimizing gcd](the-ordinary-rate-at-every-maximizing-input.md#the-log-measure-of-the-minimizing-gcd), set $u=\ln\sqrt2$ and

~~~math
 B_v(I)=\min_{M\subseteq\Lambda_F(I)}
             \left\{\ln\det M+v(|I|-\mathop{\mathrm{rank}}M)\right\}.
~~~

Here $`\Lambda_F(I)`$ consists of the integral polynomials supported on $I\subseteq[0,L)$ and divisible by $F$, and we use covolumes in spans. Let $M$ now be the greatest-rank minimizer for $`B_u([0,L))`$, with codimension $k$ and primitive polynomial gcd $G$ of positive leading coefficient. Write $g=\deg G$ and $`J_G(W)`$ for the log covolume of the first $W$ coefficient shifts of $G$ less $`W H_G`$.

**Theorem.** Suppose $`0<\delta\le1/2`$, $`b-H_F\le\delta`$, and $b\ln(e/\delta)$ is below a sufficiently small absolute constant. Then $M$ is nonzero, $F\mid G$, $G$ is monic with unit constant term, and

~~~math
 \boxed{\begin{aligned}
          H_G&\le b+\delta,
          \\ 0\le B_u([0,L))-L H_G&\ll L\delta\ln^4(e/\delta),
          \\ g\le k&\ll L\delta\ln^4(e/\delta),
          \\ J_G(W)&\ll L\delta\ln^4(e/\delta)
                    \left(1+\frac{\ln(W/L)}{\ln(e/\delta)}\right)
                                          \quad(W\ge L).
 \end{aligned}}                                                       \tag{1}
~~~

All constants are absolute. In particular, with $1\le K\le t^{7/10}$, $b\ll t^{-1/10}$, $`b-H_F\ll K/t`$ and $L\le W\le Lt^{12}$, the degree and shift excess are both $O(L(K/t)\ln^4 t)$ as $t\to\infty$.

## A partition with random additions

Write $D=[0,L)\cap\mathbb Z$. The [initial lattice comparison and nesting](the-ordinary-rate-at-every-maximizing-input.md#the-log-measure-of-the-minimizing-gcd) give $`B_u(D)\le48bL`$, $`H_G\le48b`$ and the stated properties of $G$. Moreover at every threshold $`0<v\le u`$, on every subset, the same value $`B_v`$ is obtained by requiring divisibility by $G$. Indeed a minimizing lattice on the smaller set at the lower threshold embeds into $M$.

Take a power of two $a\asymp\ln(e/\delta)$, with a sufficiently large absolute proportionality constant. Since $`aH_G`$ is sufficiently small, use [sampling the past](weighted-binary-atoms-after-revealing-the-mask.md#sampling-a-past-and-charging-its-determinant) for the expanding roots of $G$. With its notation, $T$ is inverse multiplication by $X$, $`v_0`$ represents the constant one in Taylor coordinates, and $Q$ is the full past Gramian. There is a partition of $\mathbb Z$ into $a$ classes $U$ with

~~~math
     Q/(2a)\le Q_i^U\le Q,\qquad
     Q_i^U=\sum_{j\le i,\ j\in U}
             T^{i-j}v_0v_0^{\mathsf T}(T^{i-j})^{\mathsf T}
                       \quad(i\in\mathbb Z).
~~~

Choose a class uniformly and adjoin each integer outside it independently with probability $p$, giving a random set $E$. Translate $E$ by a uniform integer in $[0,R)$ and intersect with $D$, obtaining $`I_p`$. We use $`p_0=1/a\le p\le1`$. In particular, at $`p_0`$ every site has the same inclusion probability $\rho=2/a-1/a^2$.

The translated enlarged set $E'$ still satisfies the same Gramian bounds. For it define

~~~math
     s_i=H_G+\tfrac12\ln(\det Q_i^{E'}/\det Q_{i-1}^{E'}).
~~~

By the leverage estimate in the sampling argument, $`s_i`$ vanishes off $E'$ and satisfies $`0\le s_i\le4aH_G\le u/16`$. Thus

~~~math
                   B_{u/16}(I_p)\ge\sum_{i\in D}s_i .
~~~

For clarity, after ordering a lattice basis by increasing last index and orthogonalizing it, a row ending at $i$ still has a nonzero integral last coefficient and vanishes at the expanding roots with their required multiplicities. Expressing this last column by earlier ones and allowing the entire earlier set $E'$ gives squared row norm at least $`e^{2s_i}`$ by the inverse Gramian formula. A missing last index pays $u/16$.

Before the random translation, the partial sums of $`s_i-H_G`$ over every finite interval are bounded in absolute value by a fixed constant depending only on $G,a$, by telescoping. Averaging translations for each site and then summing therefore gives a constant $`C_{G,a}`$ with

~~~math
              \mathbb E B_{u/16}(I_p)\ge L H_G- C_{G,a} L/R           \tag{2}
~~~

uniformly in $p$. No common limit distribution of the translated partitions is needed.

At $`p_0`$ use Hölder with weights equal to the probabilities of the masks. In radians write $`\theta_i`$ for the phase at the $`i`$th column of the remainder map under a uniform character, and $V(y)=1-\cos y$. Since every site has probability $\rho$, the weighted geometric mean of the functions $`\exp(-\sum_{i\in I}V(\theta_i)/(4\rho))`$ is $`\exp(-\sum_{i\in D}V(\theta_i)/4)`$. Fourier inversion, $`|\cos(y/2)|\le e^{-V(y)/4}`$ and the reciprocal peak bound give

~~~math
   bL\ge \mathbb E\left[-\ln\int
           \exp\left(-\frac1{4\rho}\sum_{i\in I_{p_0}}V(\theta_i)\right)\right]
       \ge (1-Ce^{-ca})\mathbb E B_u(I_{p_0}).
~~~

The second inequality is the [large-parameter Gaussian bound (4)](../2026-12-20/random-binary-masks-recover-the-lattice-cost-for-every-list.md#large-parameters) since $1/(4\rho)\ge a/8$. Thus for our choice of $a$,

~~~math
             \mathbb E B_u(I_{p_0})\le (b+\delta)L .                 \tag{3}
~~~

Sending $R$ to infinity in (2) at $`p_0`$ and using (3) gives $`H_G\le b+\delta`$.

## Integrating the excess

For each fixed mask $I$, let $`k_v(I)`$ be the codimension of the greatest-rank minimizer at $v$. The [single-site estimate (5)](../2026-12-18/retaining-the-lattice-cost-on-a-random-mask-of-the-ordinary-powers.md#what-deleting-one-coordinate-costs) at $v=u/2$ gives

~~~math
   \sum_{i\in I}(B_u(I)-B_u(I\setminus\{i\}))
       \le \frac{u/2}{1-e^{-u}}\, k_{u/2}(I)
       \le 4\left(B_u(I)-B_{u/16}(I)\right).                          \tag{4}
~~~

Indeed each inactive site costs at most $u$. On an active site let $`p_i`$ be the squared norm of the projection of its coordinate unit vector off the minimizing span at $u/2$. Then $`p_i\le1-e^{-u}`$, and the cost is at most $`-\frac12\ln(1-p_i)\le (u/2)p_i/(1-e^{-u})`$. The coefficient exceeds $u$, and the sum of the active $`p_i`$ plus the number of inactive sites equals the codimension. For the second inequality use $`B_u-B_{u/16}\ge(7u/16)k_{u/2}`$ by concavity and the right derivative at $u/2$. The ratio $8/(7(1-1/\sqrt2))$ is less than four.

Conditional on the initial class and translation, all other sites of $D$ are independent additions. Differentiate their finite product law. Multiplying by $p$ gives the expected sum of deletion costs over the retained additional sites. Since costs are nonnegative we can use the entire sum in (4). Hence by (2),

~~~math
       f_R(p)=\mathbb E B_u(I_p)-L H_G+C_{G,a}L/R\ge0,\qquad
                         p f'_R(p)\le4 f_R(p).
~~~

Consequently $`f_R(1)\le a^4 f_R(p_0)`$. Use (3), $`H_G\ge H_F\ge b-\delta`$ and send $R$ to infinity. This proves the second line of (1).

## Returning to the full shift lattice

Jensen on the orthogonalized rows gives $`\ln\det M\ge(L-k)H_G`$. Thus $`k(u-H_G)\le B_u(D)-L H_G`$, and $`u-H_G\ge u/2`$ by smallness of $b$. Since the rows are multiples of $G$, we have $g\le k$. This proves the third line.

For the last line use the [shift argument at the actual gcd](the-cost-of-all-substitutions-at-a-first-success.md#the-lattice-at-the-actual-successful-width). For some $0\le j\le k$ the saturated sum of the shifts through $j$ is the full shift lattice of $G$ at width $L+j$. The new ranks cost at most $u$ each, so

~~~math
       J_G(L+j-g)\le \ln\det M+u(k+j-g)-(L+j-g)H_G
                      \le B_u(D)-L H_G+uk .
~~~

Here $j-g$ may be negative, and its coefficient in the difference is $`u-H_G\ge0`$. The desired bound follows at $L$ by monotonicity and concavity since $g\le k\le48bL/u\le L/2$. Finally $\ln(L/g)\gg\ln(e/\delta)$ by the degree bound and $g\le L/2$. Apply [width comparison (7)](the-cost-of-all-substitutions-at-a-first-success.md#the-optimizing-density) from $L$ to $W$, starting at a fixed large multiple of $L$ if necessary. This proves (1).
