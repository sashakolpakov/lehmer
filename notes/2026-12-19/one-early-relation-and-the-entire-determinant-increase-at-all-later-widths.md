# One early relation and the entire determinant increase at all later widths

Let $p$ be an odd prime and $x\ne0$ modulo $p$. Write $Y_N$ for the number of distinct ordinary binary subset sums of $1,x,\ldots,x^{N-1}$, with no restriction on $N$. For the integer lattice $\Lambda_N$ of relations at these sites put

~~~math
          B_t(N)=\min_{M\subseteq\Lambda_N}
             \big((N-\mathop{\rm rank}M)t+\ln\det M\big).
~~~

Use Euclidean covolumes in the real spans and $\det0=1$. The binary sum and the lattice cost here are at the original multiplier.

Fix $0<\lambda\le10^{-14}$, put $v=\tfrac12\ln(1/(2\lambda))$ and $c_\lambda=\ln(1/(1250000\sqrt\lambda))>2$. Suppose at an early width $m$ the greatest-rank minimizer for $B_\lambda(m)$ has among its rows a family using every coordinate, and consists of all multiples in width $m$ of a monic polynomial $Q$ of degree $d\ge1$ with unit constant coefficient. Put $H=\ln M(Q)$ for its log Mahler measure. For $j\ge m$ let $D_j$ be the log volume of the $j-d$ coefficient shifts of $Q$ in width $j$, and put $E_j=D_j-(j-d)H$.

**Theorem.** Simultaneously at every $N\ge m$,

~~~math
    \boxed{\displaystyle
        \ln Y_N\ \ge\ B_v(N)-E_m+d c_\lambda .}                       \tag{1}
~~~

In particular the right side is at least

~~~math
       B_\lambda(N)-B_\lambda(m)+mH+d c_\lambda ,                     \tag{2}
~~~

since $B_\lambda(m)=D_m+d\lambda$ and $H\le\lambda$. Thus all the increase in the cost from $m$ to $N$ contributes, with coefficient one. This includes changes of the minimizing polynomial. If the shifts of $Q$ still minimize at $N$ at the original threshold, we obtain $\ln Y_N\ge(N-d)H+E_N-E_m+d(\lambda+c_\lambda)$.

In fact $B_v(N)$ in (1) can be replaced by the possibly larger minimum **only over lattices containing all the shifts of $Q$ in width $N$**. The dimensions allowed in that minimum range from $N-d$ to $N$. The price $E_m$ occurs only at the initial width. Positive uniform growth is still open because the early excess can be large compared with the desired rate times the width.

## How early a polynomial suffices

Take $n=\lceil\log_2p\rceil$ and suppose $x$ has order at least $n$. Write $l$ for the first width at which the greatest-rank minimizer at $\lambda$ is nonzero. If $3l\le n$ there exists an $m$ satisfying the above hypotheses with

~~~math
            2l\le m\le 2l+4\lambda l.
~~~

Thus at **every** $N\ge 3l$,

~~~math
                       \ln Y_N\ge B_v(N)-(2+4\lambda)l\lambda.         \tag{3}
~~~

To see this, use the [variational inclusion and consecutive shift arguments](../2026-12-18/exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md#the-minimizing-spans). The optimizer at $l$ uses both end sites, so its translates make all sites active at every width at least $2l$. At $2l$ the codimension is at most $4\lambda l$ by summing the [coordinate projection bound (2)](the-full-small-measure-constant-for-binary-sums-at-every-prime.md#the-projection-at-a-small-fixed-threshold). Codimension decreases weakly after activation. It must stay unchanged from some indicated $m$ to $m+1$. At $m$, saturation holds since $e^{m\lambda}<p$. Hence that minimizer is exactly the lattice of consecutive shifts of a primitive $Q$ by the consecutive shift argument. Its degree is positive since the constant polynomial one is not in the kernel. Both endpoints are nonzero, and $H\le\lambda$ by Jensen on orthogonalized shifts, forcing unit end coefficients. This proves the hypotheses. Now $E_m\le D_m\le m\lambda$ gives (3).

## Keeping the earlier normalized rows

Let $A_j$ be the lattice of multiples of $Q$ in width $j$, let $W_j$ be its orthogonal complement, and let $L_j$ be the $d$ by $j$ matrix for projection to $W_j$ in orthonormal coordinates. For all $j\ge m$,

~~~math
                 \|L_j e_i\|^2\le 2\lambda                             \tag{4}
~~~

at every coordinate. Indeed this holds at $m$ by the projection bound just used. For larger widths project off the span of the shifts in any window of length $m$ containing the coordinate, then off the rest of $A_j$.

At width $m$ use the [finite triangular construction (3)–(5)](the-full-small-measure-constant-for-binary-sums-at-every-prime.md#the-finite-triangular-matrix-and-its-projected-determinant) with its [repeated-root version](the-full-small-measure-constant-for-binary-sums-at-every-prime.md#a-simultaneous-degree-and-measure-bound). There is a real lower triangular $C_m$ with diagonal one and a factorization

~~~math
         L_m C_m=F U,\qquad UU^*=I_d,\qquad
         |\det F|=e^{-(m-d)H},\qquad\|Ue_i\|\le5\sqrt\lambda .
~~~

Here the columns of $C_m-I$ have squared norm at most $3\lambda$. This construction also covers $H=0$, when $C_m=I$.

Extend to a real lower triangular $C_N$ as follows. Place $C_m$ in the last $m$ rows and columns. For each of the earlier columns place a translate of

~~~math
          u=\frac{\mathop{\rm proj}_{\mathop{\rm span} A_m} e_0}
                   {\|\mathop{\rm proj}_{\mathop{\rm span} A_m} e_0\|^2}
~~~

on the length-$`m`$ block starting at that column, filling all unassigned positions by zero. This has first coordinate one and $`\|u-e_0\|^2\le 2\lambda/(1-2\lambda)\le3\lambda`$. Each of these new columns projects to zero under $L_N$.

The last $m$ columns of $L_N$ are $R L_m$ for an invertible matrix $R$ with

~~~math
                       |\det R|=e^{D_m-D_N}.
~~~

They annihilate $A_m$ by padding. For the determinant, the first $d$ coordinate vectors together with the coefficient shifts of $Q$ form a unimodular basis at either width, by the leading coefficient one. The same is true of the last $d$ coordinate vectors by the constant coefficient. The volume of those last $d$ vectors projected off the shifts is therefore $e^{-D_j}$ at width $j$. This proves the formula by taking the ratio at the two widths. Hence

~~~math
        L_N C_N=RF\,(0\ \ U),\qquad |\det(RF)|=e^{E_m-D_N}.            \tag{5}
~~~

Only the original $d$ auxiliary rows are needed, independently of $N$.

Apply the [triangular rounding theorem](a-dimension-independent-determinant-condition-for-binary-self-affine-sets.md#the-matrix-rounding-theorem) to

~~~math
        \begin{pmatrix}
           C_N&0
           \\ (0\ \ U)/(40\sqrt\lambda)& I_d
        \end{pmatrix}.
~~~

The squared off-diagonal column bound is $3\lambda+1/64<67/3200$. For every $z\in[-1/32,1/32]^N$ append zero auxiliary inputs. As in the finite construction, some signs $s$ have $z-s=C_N w$ and $`\|(0\ \ U)w\|_\infty\le2040\sqrt\lambda`$, since each auxiliary inverse error has magnitude at most $50$. Thus $L_N(z-s)$ is in a common parallelepiped of volume

~~~math
                     (4080\sqrt\lambda)^d e^{E_m-D_N}.                \tag{6}
~~~

Signs with the same modular reading have the same projection modulo $J=L_N\Lambda_N$. Their number of different modular readings is $Y_N$ since $p$ is odd. Consequently the image of the projected input cube modulo $J$ has volume at most $Y_N$ times (6), using Euclidean volume on a fundamental domain.

## Using the small columns to enlarge the projected volume

Write $L=L_N$, $q=e^v$, $w_i=Le_i$. Thus $`q^2\|w_i\|^2\le1`$ and $`\sum_i w_iw_i^*=I_d`$. The following map of the open ball $`\|z\|<\sqrt d`$ has image in the projected input cube,

~~~math
           \Phi(z)=\frac1{32}\sum_i w_i
                              \tanh(q\langle w_i,z\rangle).
~~~

Its derivative is positive definite and at most $(q/32) I_d$. Integration on line segments gives injectivity and $`\|\Phi(z)\|\le q\sqrt d/32`$. Also

~~~math
   \begin{aligned}
        \ln\det\Phi'(z)
           &\ge d\ln(q/32)
                  -2\sum_i\|w_i\|^2\ln\cosh(q\langle w_i,z\rangle)
           \\ &\ge d\ln(q/32)-\|z\|^2 .
   \end{aligned}
~~~

For the first step expand the determinant by Cauchy–Binet. The squared maximal minors of $L$ give probability weights on the $d$-subsets, with inclusion probability $`\|w_i\|^2`$ for site $i$ by the determinant lemma applied to one column weight. Use concavity of the logarithm. The second step uses $\ln\cosh a\le a^2/2$ and (4). The ball contains $(-1,1)^d$, so the image has volume at least $(q/(16e))^d$ before taking residues.

## Paying for further modular identifications

We do not assume any lower bound on determinants of sublattices of $J$ at the new width. Define

~~~math
        \gamma=-\min_{K\subseteq J/q}\ln\det K,\qquad
        B^Q_v(N)=
           \min_{A_N\subseteq M\subseteq\Lambda_N}
               ((N-\mathop{\rm rank}M)v+\ln\det M).
~~~

Then $\gamma\ge0$ and

~~~math
                    \gamma=D_N+dv-B^Q_v(N).                            \tag{7}
~~~

Indeed $A_N$ is saturated in $\mathbb Z^N$ by monic division, so every sublattice of $J$ lifts with $A_N$ to a lattice of determinant $e^{D_N}$ times its own determinant. This correspondence gives all the competitors in (7).

Each coset of $J$ meets the ball of radius $q\sqrt d/32$ in at most $7^d e^\gamma$ points. For clarity, let $`\rho(L')=\sum_{y\in L'}e^{-\pi\|y\|^2}`$. A translate has at most the centered mass by Poisson summation. Take a minimizing $K$ in (7), with determinant $e^{-\gamma}$, and let $J'$ be the projection of $J/q$ off $K$. This $K$ is primitive. All sublattices of $J'$ have determinant at least one by lifting. So do all sublattices of the dual $K^\vee$ in its span, since every orthogonal quotient of $K$ has determinant at most one by minimality. Slicing in cosets of $K$, using Poisson summation on $K$ and then the [stable Gaussian bound (4)](a-logarithmic-digit-alphabet-for-the-exact-finite-support-bound.md#the-volume-bound) gives

~~~math
    \rho(J/q)\le\rho(K)\rho(J')
              =e^\gamma\rho(K^\vee)\rho(J')
              \le e^\gamma(1-e^{-1/(2e)})^{-d}.
~~~

Multiplication by $e^{\pi d/1024}$ gives the claimed count. Therefore the volume left modulo $J$ is at least

~~~math
              \left(\frac q{112e}\right)^d e^{-\gamma}
                = (112e)^{-d} \exp(B^Q_v(N)-D_N).
~~~

Compare with (6), cancel $e^{-D_N}$ and use $112e\cdot4080<1250000$. This proves (1) with $B^Q_v(N)$, hence also (1) as stated.

## Absorbing the entire early loss using roots on the circle

There is a degree-uniform range where ordinary binary support pays for **all** the Gram volume. Take a nontorsion monic irreducible unit polynomial $Q$ of degree $d$ with $H=\ln M(Q)\le10^{-16}$, and let $s\ge1$ count its roots on the unit circle. Put

~~~math
           \rho=H+\frac{d\ln d-\ln|\mathop{\rm disc}Q|}{2d}.
~~~

Use the notation $D_j$ also at every $j\ge d$. Write $Y_N(Q)$ for the number of distinct binary sums at a complex root of $Q$. There are absolute constants $C_1,C_2$ such that at every $N\ge C_1d(1+\rho)$,

~~~math
    \boxed{\displaystyle
       \ln Y_N(Q)\ge D_N+\frac{s}{2}\ln(N/s)
             -d\left(\rho+\tfrac12\ln(1+\rho)+C_2\right).}            \tag{8}
~~~

For an odd prime of bit length $n$ at which $Q(x)=0\bmod p$, take $\lambda=10^{-14}$. For a sufficiently large absolute $C$, we obtain the finite bound

~~~math
       \boxed{\displaystyle
             n\ge s\big(C d\ln(2d)\big)^{d/s}
                   \quad\Longrightarrow\quad
              \ln Y_n\ge D_n+d\lambda\ge B_\lambda(n).}              \tag{9}
~~~

For a Salem polynomial this requires only $n\ge C' d^2\ln(2d)$ since $s=d-2$. Neither the constants nor the starting width in these estimates depend on how close any pair of conjugates may be.

### A starting width from the discriminant

The [power basis Gram determinant and Vandermonde bounds](../2026-12-18/a-gram-determinant-upper-bound-on-the-first-bit-loss.md#the-two-gram-matrices) give, for $j\ge d$,

~~~math
          D_j\le(j-1)H+\tfrac d2\ln j
                          -\tfrac12\ln|\mathop{\rm disc}Q|.
~~~

In particular $0\le\rho\le H+\tfrac12\ln d$, using $D_d=0$ for the first inequality. Also

~~~math
                 E_j\le d\left(\rho+\tfrac12\ln(j/d)\right).
~~~

Choose $m=\lceil C_1 d(1+\rho)\rceil$ with $C_1$ sufficiently large, and put $h=\lfloor m/2\rfloor$. At this width (4) holds without assuming that $Q$ comes from a minimizer. Indeed each coordinate belongs to some length-$`h`$ block as an endpoint. Its squared projection onto $W_m$ is at most that for the endpoint of $W_h$, since we can project off just the shifts inside the block. At either endpoint the latter squared norm is $1-e^{-2(D_h-D_{h-1})}$, by the determinant lemma on the power basis Gram matrix, since deleting either end leaves the same shorter determinant. The successive increments of $D_j$ decrease weakly, since the norm of the last shift after orthogonalization is the least coefficient norm of $Q$ times a real monic polynomial of prescribed degree, and multiplication by the variable preserves the norm. Thus

~~~math
           D_h-D_{h-1}\le H+\frac{E_h}{h-d}\le\lambda
~~~

by the choice of $C_1$, uniformly in $\rho$. Together with $H\le\lambda$ this suffices for the triangular construction and for (6).

### A determinant estimate for the projected cube

For the native reading the kernel consists exactly of $A_N$, so the projection modulo $J$ in the proof of (1) is just the projection itself. Write $`\ell_i=\|L_N e_i\|^2`$. The volume of the projection of a cube of side one is the sum of absolute maximal minors of $L_N$ by the [zonotope formula](../2026-12-18/the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md#counting-the-projected-cube). With the squared minors as probability weights $p_I$, its logarithm is at least

~~~math
       \sum_{I:p_I>0}p_I\ln(1/\sqrt{p_I})
                        \ge \tfrac12\sum_i \ell_i\ln(1/\ell_i).
~~~

The first inequality is Jensen's inequality and the second is Hadamard's inequality followed by the inclusion probability formula used above.

Let $l_i$ be the diagonal entries of the orthogonal projection onto the span of the length-$`N`$ geometric sequences of the $s$ unit-circle roots. The span is conjugation invariant, hence the same diagonal entries result from taking real and imaginary parts over the reals. It lies in $W_N$, so $0\le l_i\le\ell_i$ and $\sum l_i=s$. By [McBee, Sharp leverage bounds for sparse Fourier sums, Theorem 2](https://hexagonmath.org/pdf/2612.01750v1#page=2), an unrefereed preprint,

~~~math
               l_i\le \frac{192s}{\sqrt{(i+1)(N-i)}} .
~~~

Consequently $\sum_i l_i\ln(1/l_i)\ge s\ln(N/s)-O(s)$. Indeed with $r_i=\min(i+1,N-i)$ the loss is bounded by a constant times

~~~math
             \frac{s}{\sqrt N}\sum_{r=1}^N
                     r^{-1/2}(1+\ln(N/r))\ll s
~~~

by integral comparison. Since $l_i\le\ell_i\le2\lambda<1/e$ by (4), increasing $l_i$ to $\ell_i$ can only increase this entropy sum. We conclude that the projected input cube of side $1/16$ has log volume at least $(s/2)\ln(N/s)-O(d)$. Comparing with (6) and using the estimate for $E_m$ proves (8).

Finally under the size condition of (9), $n$ is at least a sufficiently large absolute multiple of $d\ln(2d)$, and $d\ln n+(n-1)H<\ln p$. Thus every modular equality between binary sums lifts. Otherwise its nonzero difference polynomial would have a nonzero resultant with $Q$ divisible by $p$ and of absolute value at most $n^d e^{(n-1)H}$. Hence $Y_n=Y_n(Q)$. In (8) use $\rho\le H+\tfrac12\ln d$ to see that the term $(s/2)\ln(n/s)$ absorbs the entire loss plus $d\lambda$, proving (9).

## A bound at every distance from the unit circle

The gain in (8) has a version counting the off-circle roots too. Keep the hypotheses for (8) except that $s$ may be zero. Put $r_\beta=|\ln|\beta||$ at a root of $Q$ and $\ln^+u=\max(0,\ln u)$. Enlarging the absolute constant $C_2$ if necessary, one can replace the gain $(s/2)\ln(N/s)$ there by

~~~math
       \boxed{\displaystyle
        \frac12\sum_{\beta:Q(\beta)=0}
                 \ln^+\frac{1}{d\max(1/N,r_\beta)}.}                   \tag{10}
~~~

The $s$ terms from unit roots already give $(s/2)\ln(N/d)$, differing from the earlier gain by at most $d/(2e)$. The same proof as for (9) transfers this bound to every reducing prime at bit length $N$ with $d\ln N+(N-1)H<\ln p$. In particular (10) applies to varying polynomials before near-unit roots become distinguishable by their radial growth.

### Extending the projection estimate

Here is a proof with absolute constants. It uses the spectral factorization method of [McBee, Lemma 2.1 and Theorem 2](https://hexagonmath.org/pdf/2612.01750v1#page=3). The change is that the polynomial must annihilate nodes throughout the complex plane. A vector of polynomials gives the required common factor. We then choose the spectral factor to retain the interior nodes and account separately for their contributions.

For $k$ distinct nonzero complex nodes $\beta$ let $P_N$ project onto the complex span of their power sequences in length $N$. We claim

~~~math
       (P_N)_{ii}\ll\frac{k}{\sqrt{(i+1)(N-i)}}+\sum_\beta r_\beta .
                                                                         \tag{11}
~~~

By reversing the coordinates and using the reciprocal nodes we may take $i\le(N-1)/2$. Use length $b=N-i$. If $k\ge b/2$ the trivial bound one suffices. Otherwise take the polynomial vector

~~~math
       V(z)=b^{-1/2}(I-P_b)(1,z,\ldots,z^{b-1})^{\mathsf T}.
~~~

Each entry is divisible by $F(z)=\prod_\beta(z-\beta)$. On the circle $`\|V\|^2=1-\psi`$, where $\psi$ is between zero and one and has mean $k/b$ by taking the trace. The nonnegative trigonometric polynomial $`\|V/F\|^2`$ has degree at most $b-1-k$. Factor it as $|B|^2$ on the circle with $B$ a polynomial of that degree or less having no zeros in the open disk, by Fejér–Riesz. Then $A=FB$ has degree below $b$, is bounded by one on the disk, and has exactly the specified open-disk roots.

Put $A=\sum_j A_j z^j$. Because the row space uses complex powers, the vector of **conjugated** coefficients of any multiple of $A$ of degree below $N$ is in the kernel of $P_N$. Use the multiple $A(z)\sum_{j=0}^i\bar A_j z^{i-j}$. Its coefficient at $i$ is $\sum_{j\le i}|A_j|^2$ and its squared coefficient norm is at most this value by Parseval. Comparing with the coordinate vector yields

~~~math
      (P_N)_{ii}\le1-\sum_{j\le i}|A_j|^2
        \le \frac{1-\int|A(R e^{it})|^2\,d\mu(t)}{1-R^{2i+2}},
         \qquad R=1-\frac1{i+1},
~~~

where $\mu$ is normalized arc measure. The denominator is bounded below by $1-e^{-2}$. Write $A=A_{\rm out}$ times the Blaschke factors at the open-disk roots, with $A_{\rm out}$ a polynomial free of such roots. Each removed factor adds at most

~~~math
      \int\left(1-\left|\frac{R e^{it}-\beta}{1-\bar\beta R e^{it}}
                    \right|^2\right)d\mu(t)
          =\frac{(1-R^2)(1-|\beta|^2)}{1-R^2|\beta|^2}
          \le2r_\beta
~~~

to the numerator by geometric summation.

For completeness the remaining estimate is
$1-\int|A_{\rm out}(R e^{it})|^2 d\mu(t)\ll k\sqrt{(1-R)/b}$. Set $H_0=-\ln(1-\psi)$ on the circle. Inside the disk, $-\ln|A_{\rm out}|^2$ is its Poisson integral by factoring the polynomial, with unit roots handled by radial limits. Consider the components $I$ of $`\{\psi>1/2\}`$ where the supremum exceeds $3/4$. Their total angular length is $O(k/b)$ by the mean of $\psi$, and the integral of $H_0$ off them is $O(k/b)$ since $H_0\le4\psi$ there. At an endpoint of an arc of length $L$, the modulus of $A_{\rm out}$ is $1/\sqrt2$. At radius $1-1/(16b)$ on the same ray it is still above $1/2$ by the polynomial derivative bound $|A_{\rm out}'|\le e b$ on the disk. Indeed on the circle of radius $1/b$ around any point of the disk, $|A_{\rm out}|\le(1+1/b)^b$ by the maximum principle applied also to its reversal. Moreover $L\gg1/b$ by differentiating $\psi$, which has derivative bounded by $2b$ from its projection formula. On that arc the Poisson kernel at the chosen interior point is $\gg1/(bL^2)$, giving $`M_I=\int_I H_0\,d\mu\ll bL^2`$.

Use $1-e^{-y}\le\min(1,y)$ and subadditivity of this last function for $y\ge0$. For each arc the integral of its truncated Poisson contribution at radius $R$ is $O(L+\sqrt{(1-R)M_I})$, by integrating $\min(1,C(1-R)M_I/x^2)$ outside the arc at distance $x$ from it. This kernel bound holds for $R\ge1/2$ and also for $R=0$. Summing and using $1-R\ge1/b$ proves the remaining estimate. This gives (11).

### Integrating over the roots that are close enough

For $u\ge0$ let $S_u$ consist of the roots with $\max(1/N,r_\beta)\le e^{-u}/d$ and put $k_u=|S_u|$. Its power space is contained in $W_N$ over the complex numbers. Its diagonal projection entries sum to $k_u$ and are bounded above by the full diagonal entries $\ell_i$. At most $de^u$ of the latter exceed $e^{-u}$ since their sum is $d$. On this exceptional set sum (11) for the nodes in $S_u$, taking the largest possible contributions near the two ends. This gives

~~~math
  \sum_{\ell_i\le e^{-u}}\ell_i
    \ \ge\ k_u-C k_u\sqrt{\frac{de^u}N}
                     -Cde^u\sum_{\beta\in S_u} r_\beta .
~~~

Integrate over $u\ge0$. The left side gives $\sum_i\ell_i\ln(1/\ell_i)$, while $`\int k_u\,du`$ gives twice (10). The square-root error integrates to $O(d)$ since $k_u\le d$ and it vanishes beyond $\ln(N/d)$. In the last error each nonzero $r_\beta$ contributes $O(1)$, since it is included only while $de^u r_\beta\le1$. Thus the entropy lower bound on the projected volume proves (10).
