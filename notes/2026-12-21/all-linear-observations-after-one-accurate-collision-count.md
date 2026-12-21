# All linear observations after one accurate collision count

## One hypothesis in a prime cycle

Take the [single-multiplier experiment](an-abel-sum-at-one-multiplier-and-a-tauberian-bound-on-missing-orders.md#a-finite-test-in-one-prime-cycle). Thus $p$ has bit length $N^2$, $`\sqrt p<\mathrm{ord}_p(x)\le(p-1)/2`$, and for a uniform binary word $f$ of length $m$ put

~~~math
          Y_{j,m}(f)=f(T)\bmod (T-x)^j
                   \in \mathbb F_p[T]/((T-x)^j).
~~~

Use the first $j$ Taylor coefficients as coordinates. All words start at zero. Let $`w_j(m)`$ be minus the log probability that two independent copies agree in this vector, $`u_j=w_j(jN)`$, $`u=u_1`$, $t=u/N$. All logs are natural. Suppose that for fixed $R\ge1$, $`0<b\le1`$ and large $k\le N$ we have

~~~math
        R^{-1}\le k\sqrt t\le R,\qquad
                   |u_k/u-k^2|\le 2^{-\lceil k^b\rceil}.             \tag{1}
~~~

Fix $`0<a<1`$ with $a\le b$. Consider a list of **independent** words. Take the vector $Y$ of their readings $`Y_{j,m}`$, its support $A$, and the difference $D=Y-Y'$ with an independent copy. Allow the following choices for each word, with $`c_{a,b}>0`$ sufficiently small.

* The word in (1), with $(j,m)=(k,kN)$.
* Any $`1\le j\le c_{a,b} k`$ at **any** length $m\ge jN$.

A projection of the first type can in particular use any order through $k$ at the same length. Write

~~~math
                E= e^{-c k^a}\sum_{(j,m)} mjt .                      \tag{2}
~~~

The sum includes repetitions. Here $c>0$ can depend on $R,a,b$. When using only the first type, one may take $a=b=1$ for a hit at precision one.

**Theorem.** Let $L,H$ be arbitrary linear maps on the vector of readings. Write $`h(L)=\ln|LA|`$ and use $(L,H)$ for their joint map. Simultaneously for all these maps,

~~~math
  \begin{aligned}
       -\ln\Pr(LD=0)&=h(L)+O(E),
       \\ -\ln\Pr(HD=0\mid LD=0)
           &=h(L,H)-h(L)+O(E).
  \end{aligned} \tag{3}
~~~

Zero is a most likely value of the conditional reading in the second line. Its **log support and every nonnegative Rényi entropy**, including Shannon entropy, agree with the same difference to error $O(E)$. The assertions hold for zero maps and with no bound on the number of equations. In the second type alone all nonnegative Rényi entropies of $LY$ itself equal $h(L)+O(E)$. In general this last assertion holds through order two.

Here is the corresponding overlap statement. Cut a word into consecutive blocks of lengths $`m_i\ge jN`$ for $`j\le c_{a,b} k`$, or use blocks of length $kN$ for order $k$. Write $`M=\sum_i m_i`$. Under a full return of order $j$ the vector of intermediate difference sums at **all** cuts has log support, negative log peak and Shannon entropy equal to

~~~math
            \boxed{\displaystyle
               \sum_i w_j(m_i)-w_j(M)+O(E).}                         \tag{4}
~~~

Indeed the block readings add with coefficients $`T^{\sum_{l<i}m_l}`$ in the quotient, all invertible. The total and successive partial sums recover every block. Apply (3) to the total and then to the vector of cuts. This argument permits two independent returns and additional observations across the copies. For example, at a common cut one can predict the difference of their two states after any prescribed nonzero scalar and power shift of the second state. A list of $J$ guesses for any conditional observation in (3) succeeds with probability at most $J\exp(h(L)-h(L,H)+O(E))$.

## A counting argument for the projections

It is enough to prove for each block of support $`A_i`$ and collision cost $`w_i`$ that

~~~math
        \ln |2A_i-2A_i|\le w_i+O(E_i),                               \tag{5}
~~~

where $`E_i`$ is its contribution to (2). Here $`2A_i=A_i+A_i`$, and the support contains zero. For the second type we also prove negative log peak at least $`w_i-O(E_i)`$. The errors in (5) add on products. Put $`w=\sum_i w_i`$. By Cauchy–Schwarz, $`|A|\ge e^w`$.

For any linear map $L$, a fiber in $A$ has size at most $`|A+A|/|LA|`$ by adding to it one representative of each image. Summing the squared fiber masses and applying Cauchy–Schwarz within each fiber gives

~~~math
       |LA|^{-1}\le\Pr(LD=0)
                    \le \frac{|A+A|}{|LA|} e^{-w}.
~~~

This proves the first line of (3) and its order-two consequence. The same fiber bound using the peak of $Y$ proves the unconditioned peak claim when all blocks have the second type.

Write $J=(L,H)$. The second line of (3) follows by division, and the conditional maximum is attained at zero by Cauchy–Schwarz on the law of $JY$ and a translate. To bound the support, add the images under $J$ of representatives of $LA$ to the possible values $(0,HD)$ under the condition. All sums are distinct. Also a largest fiber of $J$ in $A$ has size at least $`|A|/|JA|`$. Subtracting its elements from representatives in $2A-A$ gives

~~~math
 \begin{aligned}
    |LA|\,|\mathrm{supp}(HD\mid LD=0)|
        &\le |J(2A-A)|
        \\ &\le |JA|\, |2A-2A|/|A|\le |JA|e^{O(E)} .
 \end{aligned}
~~~

This proves all the conditional claims. Only the block estimates remain.

## A small ordinary lift and the largest order

For a monic unit polynomial $G$ let $`F_G(m)`$ be the log covolume of the fitting shifts in width $m$. We first record a consequence of [the propagation proof (6)–(8)](an-abel-sum-at-one-multiplier-and-a-tauberian-bound-on-missing-orders.md#propagating-a-near-equality). There is a monic unit polynomial $B$ vanishing at $x$ modulo $p$ of degree $d$ with

~~~math
                d\ll u e^{-c k^b},\qquad
                F_B(N)\le u+O(u e^{-c k^b}).                         \tag{6}
~~~

For $`b<1`$ use the no-loss estimate there at $s=1$. For $b=1$ use just the decomposition $`q_1=k`$ in (7) there, with $\gamma=1/2$. Before the uniform relaxation over $s$, the relative error is $`O(t^{-1}e^{-c/\sqrt t})=O_R(e^{-c_R k})`$. Thus $`d_1+L_1 l_1\ll_R u e^{-c_R k}`$ there, and the bound on $`F_B`$ follows from (6) there.

We use this elementary counting bound. If a reading in width $m$ has a lattice of relations $M$ of codimension $D$, then digits in $[-2,2]\cap\mathbb Z$ give at most

~~~math
                  (\det M)5^D\binom mD^{1/2}                          \tag{7}
~~~

values. Indeed project the integer cube off the span of $M$. The projected integer lattice has covolume $1/\det M^{\rm sat}$ by complementary minors, with $M^{\rm sat}$ the integer saturation. For packing one may use a fundamental domain inside the projection of the centered unit cube. The projections of some $D$ coordinate vectors span a full-rank sublattice, and its centered parallelepiped contains such a domain up to boundaries. The enlarged projected cube has volume at most $5^D\binom mD^{1/2}$ by the zonotope volume formula and Cauchy–Binet. Each projected value costs at most the index of $M$ in $M^{\rm sat}$, proving (7).

The [power bound (5)](../2026-12-18/a-common-algebraic-lift-for-two-slow-power-readings-at-one-prime.md#raising-a-polynomial-and-changing-the-width) gives

~~~math
                 F_{B^k}(kN)\le k^2(F_B(N)+d/2).
~~~

These shifts are relations for the first type. By (6), $kd\ln(eN/d)\ll k^2u e^{-c'k^b}$ after decreasing the constant, since $`\ln(1/t)=O_R(\ln k)`$ and $z\ln(eN/z)$ increases up to $N$. Now (7) and (1) prove (5) for that type.

## Keeping the short recurrence at every later length

For the second type choose $\gamma$ strictly between $b$ and one if $`b<1`$, and strictly between $a$ and one if $b=1$. In the [movable threshold proof](an-abel-sum-at-one-multiplier-and-a-tauberian-bound-on-missing-orders.md#an-estimate-with-a-movable-exponent), use the fraction $`1/(2q_0)`$ there for $`c_{a,b}`$. At $s=j$ that proof gives

~~~math
     t_j=u_j/(jN)\asymp jt,\quad \tau=t_j^\gamma,\quad
     D=\deg A_j\ll j^2u e^{-c k^a},\qquad F_{A_j}(jN)\ll j^2u .        \tag{8}
~~~

In fact (8) there controls both the degree of $`B_j`$ and the difference in degrees. Write $`S_r`$ for all fitting shifts of $`A_j`$ at width $r$. For $m\ge jN$ put $`\Lambda_m`$ equal to the integer lattice of all relations for $`Y_{j,m}`$, and set

~~~math
          V(m)=\min_{S_m\subseteq M\subseteq\Lambda_m}\ln\det M.
~~~

We prove

~~~math
      -\ln\max_y\Pr(Y_{j,m}=y)\ge V(m)-O(D+m e^{-c/\tau}).             \tag{9}
~~~

This suffices by (7), since $D\ln(em/D)+m e^{-c/\tau}\ll mjt e^{-c'k^a}$ from (8), $j\le k$ and $`t\asymp_R k^{-2}`$. For the degree term divide by $m$ and use monotonicity of $z\ln(e/z)$ for $`0<z\le1`$ at $z=D/m\le D/(jN)$. In particular both the collision cost and the negative log peak at every later width equal $V(m)$ up to this error.

Here are details of (9). At the last common tie $`n_0\le jN`$ in the movable threshold proof, $`n_0\ge jN-3D`$, the lower minimizer is exactly $`S_{n_0}`$. Use the [varying Gaussian construction through (11)](a-varying-gaussian-weight-for-the-error-at-the-square.md#inserting-the-new-sites) with its initial interval $I$ and weights $`q_i\ge1`$. Use $\beta=2\pi^2/5$ in place of $4\pi^2/5$. All its comparisons through (11) use only a fixed positive Gaussian coefficient, and we retain $`\mathbb E_I q_i\le5/4`$. Thus for each $I$ the ratio of the integral on the period torus perpendicular to $`S_{n_0}`$ to the ordinary weighted Gaussian integral on its real perpendicular space has logarithm at most $O(jN e^{-c/\tau})$. The numerator uses summed Gaussian factors on $I$ and nearest Gaussian factors elsewhere, as in that proof.

Continue from $`n_0`$ to $m$ with **only** the fitting shifts of $`A_j`$, giving each further site weight one. The log determinant increment after $`n_0`$ is at most $O(jt)$ by (8), $`n_0\sim jN`$ and concavity of shift volumes. Orthogonalizing the new end shift leaves its last entry one, and its old part has squared norm $O(jt)$, hence also squared norm $O(jt)$ in the dual weighted metric after weighted projection. The single-phase insertion bound from that same proof costs $O(e^{-c/\tau})$ in the log ratio at each step, since $jt\ll\tau$. There are no new relations on the old sites. All squared coordinate projections on the terminal perpendicular space are $O(\tau)$, by the projection estimate at $`n_0`$ in the [slice comparison](a-varying-gaussian-weight-for-the-error-at-the-square.md#returning-to-the-binary-integral) and the end shifts just used. Padding the earlier fitting shifts only decreases these squared distances.

Put $\Pi$ equal to orthogonal projection off $`S_m`$ and $`\Gamma=\Pi\Lambda_m`$. The same [enlargement of the slices](a-fixed-point-for-the-weights-at-the-square.md#passing-to-the-collision-probability) now gives

~~~math
 \max_y\Pr(Y_{j,m}=y)
     \le \frac{(2/\pi)^{D/2}}{\det S_m}
           \sum_{z\in\Gamma} e^{-2\|z\|^2}\,
                \exp(O(m e^{-c/\tau})).                              \tag{10}
~~~

To check the change from a collision to a point mass, Fourier inversion and absolute values use $`|\cos(\pi s)|`$ in each coordinate. For $`|s|\le1/2`$ it is at most
$\exp(-\pi^2s^2/2-P(s))$ with the convex penalty $`P(s)=20(|s|-.46)_+`$. Indeed for $`|s|\ge.46`$ the negative log after subtracting $\pi^2s^2/2$ is at least $-\ln(.04\pi)-\pi^2/8>.8$. Also $P(.496)>\ln2$, so the half-weight cutoff with displacement $1/500$ still works. On each affine slice the Gaussian after taking the minimum has exponent $`-\pi^2\|y\|^2/2`$ by convexity. Its centered integral gives the prefactor and sum in (10) by Poisson summation. The weighted enlargement uses $`\beta\mathbb E q_i\le\pi^2/2`$ and variances $O(\tau)$, giving the stated error.

Finally choose a lattice $K\subseteq\Gamma$ minimizing $\ln\det K$ in its span over all ranks. Then $`V(m)=F_{A_j}(m)+\ln\det K`$ by lifting. The dual of $K$ and the orthogonal quotient $\Gamma/K$ are weakly stable by testing kernels and extensions at threshold zero. Center the Gaussian sums on cosets and apply Poisson on $K$. The [weakly stable Gaussian bound (2)](../2026-12-18/the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md#a-gaussian-bound-relative-to-the-integer-lattice) at fixed scales gives

~~~math
          \ln\sum_{z\in\Gamma} e^{-2\|z\|^2}
                    \le -\ln\det K+O(D).
~~~

This proves (9). The estimates describe the conditional information in arbitrary systems of shift and derivative sums. They leave open the exclusion of (1) at all sufficiently small rates.

## Ingleton's inequality for four joint return tests

For four arbitrary linear maps $`L_i`$ on the same vector $Y$, let $`v_J`$ be minus the log probability of $`L_iD=0`$ for every $i\in J$. Then

~~~math
  \boxed{\displaystyle
       v_{12}+v_{13}+v_{23}+v_{14}+v_{24}
          \ge v_1+v_2+v_{34}+v_{123}+v_{124}-O(E).}                  \tag{11}
~~~

In particular scalar multiples, shifts and changes of derivative order may be chosen jointly when specifying the four tests. This restriction goes beyond the separate bounds on each image. The proof uses the sum of four sets of return values.

Put $B=A-A$ and $`K_J(r)=rB\cap\bigcap_{i\in J}\ker L_i`$, where $rB$ is the sum of $r$ copies. For $1\le r\le4$,

~~~math
                         \ln |K_J(r)|=w-v_J+O(E).
~~~

Indeed $`\ln|5B|\le w+O(E)`$ by using digits from $-5$ through $5$ in (7), changing only the fixed constant $5$ there to $11$. For the upper bound add to $`K_J(r)`$ one representative of each joint image of $A$. For the lower bound take the differences from a fixed element of a largest joint fiber in $A$. Apply (3).

For $s=3,4$ let $`X_s=K_{1s}(1)+K_{2s}(1)`$. Each element has at most $`|K_{12s}(2)|`$ representations, by comparing first summands with any one representation. Similarly each element of $`X_3+X_4`$ has at most $`|K_{34}(4)|`$ representations as a sum of two such elements. Consequently

~~~math
       \frac{|K_{13}(1)||K_{23}(1)||K_{14}(1)||K_{24}(1)|}
            {|K_{123}(2)||K_{124}(2)||K_{34}(4)|}
         \le |X_3+X_4|\le \frac{|K_1(3)||K_2(3)|}{|K_{12}(1)|}.
~~~

For the last inequality group the terms instead by $1,2$, obtaining summands in $`K_1(2),K_2(2)`$. Adding any element of $`K_{12}(1)`$ to one summand and subtracting it from the other gives distinct representations inside $`K_1(3)+K_2(3)`$. Taking logs gives (11).
