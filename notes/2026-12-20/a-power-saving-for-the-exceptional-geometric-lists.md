# A power saving for the exceptional geometric lists

At an odd prime $p$ put $n=\lceil\log_2p\rceil$. For $x\in\mathbb F_p^\times$ write

~~~math
   S(x)=\left\{\sum_{i=0}^{n-1} b_i x^i : b_i\in\{0,1\}\right\},
   \qquad S_k(x)=\left\{\sum_{i=0}^{n-1} b_i x^i :
                   b_i\in\{0,1\},\ \sum_i b_i=k\right\}.
~~~

We count distinct residues in each set. We strengthen the [jump of one slot](the-last-independent-dilate-at-a-small-unit.md#a-jump-of-one-slot-with-prescribed-cardinalities) in three ways. The list of directions can have length exponential in $n$, the exceptional proportion is exponentially small, and every target above the transition has a number of representations comparable to the mean.

## The transition

Fix an integer $D\ge204$. Suppose $\beta$ is a nontorsion algebraic unit of degree $d$ such that no quotient of two distinct conjugates is a root of unity. Assume its log Mahler measure $H$ satisfies

~~~math
                \frac{\ln2}{D+2/3}\lt H<\frac{\ln2}{D+1/3}.                \tag{1}
~~~

Set

~~~math
          U=\lfloor D/204\rfloor,\qquad
          \kappa=\frac1{16D(D+1)(D+2)},\qquad R=\lfloor p^\kappa\rfloor .
~~~

**Theorem.** For every sufficiently large $p$ and every reduction $\beta\mapsto x\in\mathbb F_p$, the order of $x$ is at least $n$. Outside a proportion at most $p^{-\kappa}$ of the nonzero $y$, the following statements hold simultaneously. Choose any nonempty $`J\subseteq\{0,\ldots,R\}`$, any integers $1\le a_j\le U$ and the map

~~~math
             (z_j)_{j\in J}\longmapsto \sum_{j\in J} y^j z_j ,
                           \qquad w=\sum_{j\in J}a_j.
~~~

* For $w\le D$ the map is injective on $\prod_{j\in J} S(x^{a_j})$.
* For $w>D$ prescribe any integers $k_j$ with $|2k_j/n-1|\le1/64$. Let $N(z)$ count the preimages of $z$ in $\prod_{j\in J} S_{k_j}(x^{a_j})$. Then

~~~math
       \boxed{\displaystyle
         C^{-1}\frac{\prod_{j\in J}|S_{k_j}(x^{a_j})|}{p}
            \le N(z)\le
         C\frac{\prod_{j\in J}|S_{k_j}(x^{a_j})|}{p}
                        \quad\text{for every }z\in\mathbb F_p .}        \tag{2}
~~~

The constant $C$ and starting prime may depend on $\beta,D$ only. In particular $N(z)\ge p^{1/(3D+2)}$ for sufficiently large $p$. Each factor in (2) can also be replaced by the full set $S(x^{a_j})$, with the corresponding change of domain and mean.

The hypothesis is conditional. If at any odd prime $p_0$ a multiplier $x_0$ of order at least $n_0=\lceil\log_2p_0\rceil$ has $|S(x_0)|^{3(D+1)^2}\le p_0$ at width $n_0$, then such a fixed $\beta$ exists. Indeed the [one in sixty-eight bound](../2026-12-19/the-original-binary-count-at-the-one-in-sixty-eight-cutoff.md#a-bound-at-every-prime) gives a nontorsion unit of log measure less than $(\ln2)/(3(D+1)^2)$. As in [the choice of a power](the-last-independent-dilate-at-a-small-unit.md#choosing-a-power-in-a-narrow-interval), group the conjugates by root-of-unity quotients and take the product in one class. The class products form a full orbit, have no such quotients between different classes and preserve the log measure, since all classes have equal size and moduli agree within each class. Taking powers now multiplies the log measure by the exponent, and the interval (1) is longer than the starting log measure. For this $\beta$ there are reductions at [every sufficiently large bit length](../2026-12-18/counting-strict-increases-in-the-lattice-cost-at-one-multiplier.md#recovering-the-depths-of-a-fixed-polynomial).

## The size at a prescribed count

We need the full polynomial factor from the conjugates on the unit circle. We give the details since a power of $n$ lost here would also be lost in (2).

Let $\gamma$ be a fixed nontorsion algebraic unit of log measure $h<\tfrac12\ln(49/48)$ and let $s$ count its unit-circle conjugates, with both members of each complex pair. For $\theta\in[63/128,65/128]$ let $E_\gamma(m,\theta)$ be the distinct sums of exactly $\lfloor m\theta\rfloor$ powers among $1,\gamma,\ldots,\gamma^{m-1}$. We claim, uniformly in $\theta$,

~~~math
                     |E_\gamma(m,\theta)|\asymp_\gamma e^{mh}m^s .    \tag{3}
~~~

Use real embedding coordinates with one complex plane for each nonreal pair. At a conjugate $\zeta$ all binary readings have modulus at most a fixed multiple of the radius

~~~math
        B_\zeta(m)=
           \begin{cases}
              |\zeta|^m & |\zeta|>1,
              \\ m & |\zeta|=1,
              \\ 1 & |\zeta|\lt1 .
           \end{cases}
~~~

This follows by geometric summation. Their box has volume comparable to $e^{mh}m^s$ and all radii are at least one. Packing points of the fixed lattice $\mathbb Z[\gamma]$ gives the upper bound, also for unrestricted counts and differences.

For the lower bound we use the [triangular rounding theorem](../2026-12-19/a-dimension-independent-determinant-condition-for-binary-self-affine-sets.md#the-matrix-rounding-theorem) in the [one-sided approximation argument](../2026-12-19/every-compatible-order-point-and-ideal-class-at-a-fixed-binary-cardinality.md#a-bounded-approximation-at-all-embeddings). We include the adjustment for a prescribed bias and allow $s=0$.

Let $\lambda$ run over the reciprocals of the expanding conjugates. Let $\mu$ run over the reciprocals of the unit-circle conjugates and also $1$ for the count. The points are distinct, since $\gamma$ is nontorsion. Include both members of each nonreal pair. For $0<r<1$ sufficiently close to one put

~~~math
       A(z)=\prod_\lambda\frac{1-z/\lambda}{1-\bar\lambda z}
                \prod_\mu\frac{1-z/\mu}{1-rz/\mu}
           =\sum_{j\ge0} A_j z^j .
~~~

The coefficients are real, $A_0=1$ and the boundary modulus is at most $e^h(2/(1+r))^{s+1}$. Thus $\sum_{j\ge1} A_j^2<1/48<67/3200$ by Parseval. On $M$ sites, given real $|v_i|\le1/32$, triangular rounding applied to the lower triangular matrix with entries $A_{i-j}$ for $i\ge j$ gives signs $t_i$ with

~~~math
             t_i-v_i=\sum_{j=0}^i A_{i-j}u_j,\qquad |u_j|\le50 .
~~~

For each $\xi$ among the $\lambda,\mu$ the coefficients of $A(z)/(1-z/\xi)$ are absolutely summable by cancellation of the zero. Take the coefficient of $z^{M-1}$ after multiplying by $\sum_{j=0}^{M-1}u_jz^j$. This gives

~~~math
              \left|\sum_{i=0}^{M-1}(t_i-v_i)\xi^{i-(M-1)}\right|
                              \le C_\gamma .                            \tag{4}
~~~

Choose $v_i=2\theta-1+\delta_i$ with $|\delta_i|\le1/64$. Write $\Delta(z)=\sum_{i=0}^{M-1}\delta_i z^i$. We can prescribe $\Delta(1)=0$, all $\Delta(\lambda)$ of modulus at most $c_\gamma$ and all $\Delta(\mu)$ for $\mu\ne1$ of modulus at most $c_\gamma M$, respecting conjugation, for a sufficiently small $c_\gamma>0$ and large $M$. Indeed first interpolate at the $\lambda$ by a polynomial of degree below their number and coefficient size $O_\gamma(c_\gamma)$. To adjust the other values add $g(z)B(z)$ where $g(z)=\prod_\lambda(z-\lambda)$ and $\deg B\lt M-\deg g$. The evaluation matrix $`V=(\mu^i)_{\mu,\,0\le i\lt M-\deg g}`$ satisfies $`VV^*/M\to I`$ by geometric summation. Its right inverse $`V^*(VV^*)^{-1}`$ has entries $O_\gamma(1/M)$ and gives real coefficients for conjugate-symmetric data. Divide the residual values by $g(\mu)$ and apply this inverse. The coefficients after multiplication by $g$ are $O_\gamma(c_\gamma)$ as required.

Use the bits $(1+t_i)/2$ in reverse order. By (4) their count differs from $M\theta$ by at most a constant $C_0$ depending only on $\gamma$. At the expanding and neutral embeddings their sums approximate, to bounded error, a box about $\theta\sum_{i=0}^{M-1}\gamma^i$ with radii comparable to $B_\zeta(M)$. Indeed the prescribed changes there are $\xi^{-(M-1)}\Delta(\xi)/2$. The box in these coordinates has volume comparable to $e^{Mh}M^s$, so covering it by bounded balls requires at least a constant times this many distinct readings.

Take $M=m-B$ with a fixed integer $B$ large enough that $B(63/128)>C_0+2$. Assign one word to each of the distinct readings just obtained. There are only $O_\gamma(1)$ possible counts, so a single count $k$ retains a constant fraction of the readings. Now $0\le\lfloor m\theta\rfloor-k\le B$. Append the same required number of ones on the reserved sites to each word. This preserves distinctness and proves (3).

## Volumes for the slots

Return to $\beta$ and let $s$ be its number of unit-circle conjugates. For any $a$ between $1$ and $U$, both $\beta^a$ and $\beta^{3a}$ generate $K=\mathbb Q(\beta)$ by the condition on conjugate quotients. Their log measures are $aH$ and $3aH$ and they have the same $s$. We have

~~~math
                3aH\le(\ln2)/68<\tfrac12\ln(49/48).
~~~

Put $O_a=\mathbb Z[\beta^a]$ and $V_a(u)=e^{uaH}u^s$. A nonzero element of $O_a$ reducing to zero has absolute field norm at least $p$, since its principal ideal lies in the kernel of reduction, of index $p$. Thus reduction preserves distinct binary values on the first $n$ powers of $\beta^a$. A nonzero difference has absolute norm at most $n^d e^{(n-1)aH}<p$ for large $n$. Also $x^i\ne1$ for $1\le i\le n$ by the bound $2^d e^{nH}<p$ for the norms of $\beta^i-1$.

In particular $|S_{k}(x^a)|\asymp V_a(n)$ throughout the stated count range by (3) with $\theta=k/n$. The same comparison holds for the unrestricted support, and the difference set has size $O(V_a(n))$. All implicit constants from now on may depend on $\beta,D$.

For a list of $t=|J|$ slots put $V(u)=\prod_{j\in J}V_{a_j}(u)$. If $w\le D$, then

~~~math
        V(n)=e^{nwH}n^{st}\le p^{1-1/(4D)}                            \tag{5}
~~~

for large $p$, since $D/(D+1/3)<1-1/(4D)$ and $t\le D$. A collision of distinct tuples gives a nonzero polynomial in $y$ of degree at most $R$ with coefficients from the respective difference sets. There are $O(V(n))$ candidates. Over all $O_D((R+1)^D)$ such lists the exceptional proportion is

~~~math
                       O((R+1)^{D+1}p^{-1/(4D)}).                      \tag{6}
~~~

For $w>D$ first treat lists minimal under deletion. Thus $t\le D+1$ and $w-a_j\le D$ for every $j$. Write $V=V(n)$. By (1) and (5),

~~~math
            V\ge p^{1+1/(4D)},\qquad
            V/V_{a_j}(n)\le p^{1-1/(4D)}\quad(j\in J).                \tag{7}
~~~

In fact $(D+1)H/\ln2>1+1/(3D+2)$, which will absorb any fixed factors in the lower bound for $N(z)$.

## The lattice for one list

Use the direct sum of the embedding lattices $O_{a_j}$, of total real dimension $N=dt$. For $1\le u\le n$ let $T_u$ divide each embedding coordinate in slot $j$ by the radius $B_\zeta(u)$ for $\zeta$ the corresponding conjugate of $\beta^{a_j}$. Use the Euclidean norm after scaling. Let $\Lambda_y(u)$ be the image under $T_u$ of the kernel of

~~~math
         \bigoplus_{j\in J}O_{a_j}\longrightarrow\mathbb F_p,
               \qquad (z_j)_j\longmapsto\sum_{j\in J} y^j\overline z_j ,
~~~

where the bar denotes reduction. For nonzero $y$ the map is onto by using integers in one slot. In particular

~~~math
                         \det\Lambda_y(u)\asymp p/V(u).                \tag{8}
~~~

Put $\tau=1/(8D(D+1))=2(D+2)\kappa$ and $\rho=(p^{1-\tau}/V)^{1/N}$. In a single slot scaled at $n$, any nonzero lattice element has length at least $V_{a_j}(n)^{-1/d}$ by the field norm. Packing balls gives at most $O(1+\rho^d V_{a_j}(n))$ choices of length at most $\rho$. Each $\rho^d V_{a_j}(n)$ is at least one, since

~~~math
       (\rho^d V_{a_j}(n))^t
          =\frac{p^{1-\tau}}{V/V_{a_j}(n)}V_{a_j}(n)^{t-1}\ge1
~~~

by (7). Hence there are $O(\rho^N V)=O(p^{1-\tau})$ candidate vectors of length at most $\rho$ in the scaled direct sum. A nonzero slot of such a vector has unscaled absolute norm at most $\rho^d V_{a_j}(n)<p$ by (5) for that single slot and $\rho<1$. Thus every nonzero candidate gives a nonzero polynomial in $y$ of degree at most $R$. Outside a proportion $O(Rp^{-\tau})$ we have first successive minimum $\lambda_1(\Lambda_y(n))\ge\rho$.

We now use the action of the common unit to control the **last** minimum. Put $`Q=\mathop{\mathrm{lcm}}(1,\ldots,U)`$. Multiplying every slot by $\beta^Q$ preserves each order and the kernel, since the reductions are all multiplied by $x^Q$. Its operator norm after scaling is bounded independently of $n$. Write $\lambda_i$ for the successive minima of $\Lambda_y(n)$ in increasing order. Then

~~~math
                            \lambda_N\ll\lambda_{N-d+1}.
~~~

Indeed take $N-d+1$ independent lattice vectors at the indicated radius and apply the first $d$ powers of this operator, starting with the identity. Before scaling, the rational span of the resulting vectors in $K^t$ is a $K$-subspace because $\beta^Q$ generates $K$. Its rational dimension is divisible by $d$ and is at least $N-d+1$, hence equals $N$. A rational basis gives a real basis under the full embedding, proving the comparison.

By Minkowski's second theorem and (8), for every remaining $y$,

~~~math
       \lambda_N^d\ll (p/V)\rho^{-(N-d)}
          =(p/V)^{1/t}p^{\tau(1-1/t)}\le p^{-\tau}.                  \tag{9}
~~~

Here $1/(4Dt)\ge2\tau$ by $t\le D+1$. Rounding coefficients in $N$ independent vectors of length at most $\lambda_N$ gives covering radius at most $N\lambda_N/2$. This tends to zero. It also tends to zero at any $u=n-O(1)$ with a fixed bound on $n-u$, since $`\|T_u T_n^{-1}\|`$ is then bounded.

Consequently in **any translate** of $\Lambda_y(u)$ the number of points in a ball of fixed radius $A$ is

~~~math
                             \ll_A V(u)/p .                            \tag{10}
~~~

Indeed once the covering radius is at most one, the Voronoi cells of those points lie in the ball enlarged by one and each has volume (8). The implied constant is independent of the fixed bound on $n-u$, although the starting width can depend on it.

Every tuple of readings lies after scaling at $n$ in a ball of bounded radius and has a lift in the appropriate translated lattice. Thus (10) proves the upper bound in (2) for minimal lists, even allowing unrestricted supports in any slots.

## Three progressions with a fixed number of reserved sites

We use the [three disjoint progressions](the-last-independent-dilate-at-a-small-unit.md#three-disjoint-arithmetic-progressions) with a fixed shift range. Take a large integer $r$ to be chosen independently of $n$. Set

~~~math
              L=Qr,\qquad m=\lfloor n/3\rfloor-3L,\qquad
              \theta_j=k_j/n,\qquad b_j=\lfloor m\theta_j\rfloor .
~~~

For a slot without a count constraint choose $k_j=\lfloor n/2\rfloor$. Let $E_j$ be the reduction of $E_{\beta^{3a_j}}(m,\theta_j)$ and $\sigma_j$ uniform on $E_j$. By (3) and preservation of distinct values,

~~~math
              |E_j|\asymp e^{3ma_jH}m^s\asymp V_{a_j}(3m).            \tag{11}
~~~

The implied constants here are independent of $r$. For $c=0,1,2$ let $\nu_c$ be the law of $\sum_{j\in J} y^j x^{a_j c} Z_{c,j}$, with independent $Z_{c,j}$ of law $\sigma_j$. Each tuple of the readings $x^{a_j c}Z_{c,j}$ lifts in its slots to binary words of width $3m$ on the powers of $\beta^{a_j}$. Thus (10) with $u=3m$ bounds the number per target by $O(V(3m)/p)$. By (11), $\max_z\nu_c(z)\ll1/p$.

Use $\widehat\nu(\xi)=\sum_z\nu(z)e^{2\pi\mathrm i z\xi/p}$. Plancherel gives

~~~math
        W_c=\sum_{\xi\ne0}|\widehat\nu_c(\xi)|^2
                    \le p\max_z\nu_c(z)\le C_1 .
~~~

We may choose $C_1$ uniformly over the three classes, all the counts and minimal lists, and independently of $r$ by (10) and (11). Now fix $r$ so that $L\ge4$ and $C_1^{3/2}/\sqrt{r+1}\le1/2$. Take the width sufficiently large for this fixed choice.

Independently in each class choose $h_c$ uniformly on $0,\ldots,r$ and multiply its sum by $x^{3Qh_c}$. In slot $j$ this uses the positions

~~~math
             c+3(Q/a_j)h_c+3i,\qquad 0\le i\lt m .
~~~

These positions are disjoint between classes and lie below $3(m+L)$. Write $\lambda_c'$ for the shifted law. By Jensen,

~~~math
          |\widehat{\lambda_c'}(\xi)|^2
             \le\frac1{r+1}\sum_{h=0}^r
                         |\widehat\nu_c(x^{3Qh}\xi)|^2 .
~~~

Over nonzero frequencies the squared norm is at most $W_c$ and the squared maximum at most $W_c/(r+1)$ since $3Qr<n$ and the powers are distinct. Use the maximum on one class and Cauchy–Schwarz on the other two. This gives

~~~math
             \sum_{\xi\ne0}\prod_{c=0}^2|\widehat{\lambda_c'}(\xi)|
                  \le\left(\frac{W_0 W_1 W_2}{r+1}\right)^{1/2}
                  \le\frac12 .
~~~

Fourier inversion gives each target probability at least $1/(2p)$ in the combined sum. Conditional on the shifts and all readings of classes one and two, each tuple of slot values has probability at most $1/\prod_j|E_j|$ by independence in class zero. The bound persists under averaging. Thus the number of distinct tuples per target is at least $\prod_j|E_j|/(2p)$.

Each slot has used $3b_j$ ones. Write $v=n-3m\in[9L,9L+2]$. The missing count is

~~~math
                 k_j-3b_j=v\theta_j+3(m\theta_j-b_j)
                            \in[0,v-3L],
~~~

since $\theta_j\le65/128$ and $L\ge4$. Add a fixed set of this many positions from the tail starting at $3(m+L)$ in each slot. This translates each slot and the target, preserving distinctness. Finally $V(3m)\asymp V(n)$ since $n-3m$ is bounded in terms of $\beta,D$. By (11) this proves the lower bound in (2) for minimal lists.

## All the lists at once

There are $O_D((R+1)^{D+1})$ minimal lists. The exceptional proportion from the short-vector test and (6) together is

~~~math
           O\left((R+1)^{D+2}p^{-\tau}
                    +(R+1)^{D+1}p^{-1/(4D)}\right)
               \ll p^{-(D+2)\kappa}\le p^{-\kappa}
~~~

with the implied constant absorbed for sufficiently large $p$. No exceptional set depends on the cardinalities.

Every list of weight above $D$ contains a minimal one. Fix all other slots arbitrarily and translate the target by their contribution. Summing (2) over these choices proves both inequalities with the same constant for the whole list. The stated numerical lower bound follows from the strict margin after (7). This gives the transition for the hypothesized unit. Excluding such transitions for one fixed $D$ along unbounded bit lengths remains open.
