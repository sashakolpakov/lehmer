# Counting strict increases in the lattice cost at one multiplier

Let $p$ be a sufficiently large prime, $n=\lceil\log_2p\rceil$ and $x\in\mathbb F_p^\times$ of order greater than $2n^2$. For $0\le t\le n$ let
~~~math
    \Lambda_t(w)=\{Z\in\mathbb Z[X]_{\lt w}:(X-x)^t\mid\overline Z\}.
~~~
The bar denotes reduction modulo $p$. At each depth form the integer
~~~math
    K_t=\min_A 2^{n-h}\det(AA^{\mathsf T}),
    \qquad J(p,x)=\#\{0\le t\lt n:K_t\lt K_{t+1}\},                      \tag{1}
~~~
where the rows of $A$ are $h$ independent members of $\Lambda_t(n)$ and the empty matrix is allowed. In particular $K_0=1$, $K_n=2^n$, and the sequence is nondecreasing. These minima are finite calculations. The search over rank $h$ can be restricted to Gram determinants at most $2^h$, hence to bounded maximal minors by Cauchy–Binet. Each nonzero minor specifies a coordinate projection onto a full rank integer lattice of index its absolute value. Enumerating its finitely many Hermite bases and recovering the other coordinates by the ratios of minors suffices.

Use independent fair bits to put
~~~math
    a=-\frac1n\ln\max_y\Pr\left(\sum_{i=0}^{n-1}B_i x^i=y\right).
~~~
Let $H_d$ denote the least positive log Mahler measure of an algebraic unit of degree at most $d$ and $`H_*`$ the infimum over degrees. Write $u=\ln\sqrt2$.

**Theorem.** For an absolute $c>0$ we have, at every such pair,
~~~math
   \boxed{\displaystyle
          \frac{c}{\sqrt a}\le J(p,x)\le
                           \left\lceil\frac u{H_n}\right\rceil .}       \tag{2}
~~~
The upper bound gives the exact extremal limit
~~~math
      \limsup_{p\to\infty}\ \max_{\mathop{\mathrm{ord}}_p x>2n^2} J(p,x)
                      =\left\lceil\frac u{H_*}\right\rceil              \tag{3}
~~~
with the right side infinite at $`H_*=0`$. Thus an absolute bound on the number of strict increases is equivalent to [uniform exponential growth of ordinary binary subset sums](one-integer-ratio-at-the-full-width-of-a-prime-cycle.md). At the given multiplier the support has size at least $\exp(c^2 n/J(p,x)^2)$.

A repeated modular root can make a large number of Hasse derivatives vanish for the same reason. The statistic in (1) charges only the depths where the optimized integer actually changes. This argument works at one root without a discriminant exception. The [test using several roots](one-factor-at-all-depths-and-an-abel-test-in-every-prime-cycle.md) keeps all depths. It does not bound the lengths of the constant intervals.

## The common divisor at a strict increase

Write $\det M$ for Euclidean covolume of a lattice in its span and $h(M)$ for its rank. Use
~~~math
    c_w(M)=(w-h(M))u+\ln\det M,\qquad
    B_t(w)=\min_{M\subseteq\Lambda_t(w)} c_w(M).
~~~
Then $2B_t(n)=\ln K_t$. Let $M_t$ be the greatest-rank minimizer at width $n$. We recall the [variational properties](exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md#the-minimizing-spans) below.

A minimizer is primitive inside its kernel by the determinant term. Each rank-$`j`$ orthogonal quotient of a minimizer by a primitive sublattice has determinant at most $e^{ju}$ by comparison with that sublattice. Every nonzero rank-$`j`$ sublattice in the projection of the kernel off a greatest-rank minimizer has determinant strictly greater than $e^{ju}$ by lifting it and using the tie rule. Consequently any isometric embedding of one minimizing lattice into a second kernel places it inside the second greatest-rank minimizer. Otherwise projection off the second span would contract an orthogonal quotient of the first lattice to a lattice of too large a determinant. This also proves uniqueness of the greatest-rank minimizer.

It follows that $M_{t+1}\subseteq M_t$. A nonzero $M_t$ uses both end positions. If every row had zero constant coefficient then division by $X$ would send the lattice isometrically into the same kernel since $x\ne0$, and hence back into $M_t$, contradicting the first occupied position. Multiplication by $X$ handles the other end.

For each nonzero $M_t$ let $G_t$ be the positive-leading primitive polynomial generating the rational gcd of its rows. We claim that
~~~math
            (X-x)^t\mid\overline G_t,\qquad \ln M(G_t)\lt u ,             \tag{4}
~~~
where $M(G_t)$ denotes Mahler measure. For the first assertion put $W=2n-2$. All shifts by $0,\ldots,n-2$ of $M_t$ lie in the greatest-rank minimizer at width $W$. That minimizer has determinant at most
~~~math
                              e^{Wu}=2^{n-1}\lt p.
~~~
It is saturated in $\mathbb Z^W$. Indeed it is primitive inside the kernel, so the saturation index is a power of $p$ by the exponent-$`p`$ quotient of the ambient integer lattice by the kernel. The index cannot exceed the determinant.

The rational span of these shifts contains $G_t$. Take a row $Q$ of degree $n-1$. After division by $G_t$, the shifts of $Q/G_t$ supply all its multiples that fit in width $W-\deg G_t$. Modulo $Q/G_t$ the other divided rows generate the unit ideal by the gcd property, so their shifts by exponents less than $\deg(Q/G_t)\le n-1$ span the quotient. This includes the case of a constant $Q/G_t$. Hence saturation puts $G_t$ itself into the kernel at width $W$.

For the measure assertion, take an integral basis of $M_t$ with increasing highest positions. After Gram–Schmidt each residual is still divisible by $G_t$ over the reals, with quotient of nonzero integer leading coefficient by Gauss's lemma and preservation of the top coordinate. Thus each norm is at least $M(G_t)$ by Jensen and Parseval. The inequality is strict if $G_t$ has positive degree, since $G_t(0)\ne0$ then excludes monomial residuals, the only polynomials of constant absolute value on the circle. Comparison with the zero lattice gives $\ln\det M_t\le h(M_t)u$. For constant $G_t$ the log measure is zero. This proves (4).

If $K_t<K_{t+1}$ then $M_t\ne0$ and some row is outside the next kernel. Consequently
~~~math
                          \mathop{\mathrm{ord}}_x\overline G_t=t.          \tag{5}
~~~
Order the strict increases by depth. The corresponding $G_t$ form a divisibility chain since the lattices nest. At each step after the first, the quotient acquires an irreducible factor reducing to zero at $x$ by (5). Every $G_t$ has leading and constant coefficients of modulus one by (4). A cyclotomic factor of conductor $r$ would have $\varphi(r)<n$ and $r\le2\varphi(r)^2<2n^2$, and all its reduced roots have order dividing $r$. Thus each acquired factor is the minimal polynomial of a nontorsion unit and contributes at least $H_n$. The final gcd therefore has log measure at least $(J(p,x)-1)H_n$ and strictly below $u$. This proves the upper bound in (2).

## The largest increment at the original width

Uniformly for $0\le t<n$ we claim
~~~math
                      B_{t+1}(n)-B_t(n)\ll n\sqrt a .                  \tag{6}
~~~
We may suppose $a$ sufficiently small, since the total increase is $nu$. The [auxiliary polynomial construction](simultaneous-recovery-of-all-binary-collision-multiplicities-at-slow-multipliers.md#finding-the-auxiliary-multiple-from-the-ordinary-words) gives a monic $Q$ with $Q(x)=0\bmod p$ and
~~~math
                         \deg Q+\ln T_Q(2n)\ll an,
~~~
where $T_F(h)$ denotes the covolume of the first $h$ shifts of $F$.

There is a width $n\le w\le2n$ and a lattice $R\subseteq\Lambda_{t+1}(w)$ with
~~~math
                      c_w(R)-B_t(w)\ll n\sqrt a.                       \tag{7}
~~~
Here are details for the fixed threshold $u$. Apply the [equal codimension argument](how-much-one-more-reading-can-reveal-at-every-prime.md#selecting-the-span) to the ideal $I$ of all polynomials with reduction divisible by $(X-x)^t$. At some such width the greatest-rank minimizer $M$ in the depth-$`t`$ kernel is zero or has the form
~~~math
            M=\Lambda_t(w)\cap F\mathbb Z[X]_{\lt h},\qquad
            h=h(M),\qquad \deg F=w-h
~~~
for a primitive $F$. In the zero case take $R=0$. Otherwise put $D=\deg Q$, $v=\max(h-D,0)$ and take $R=Q(M\cap F\mathbb Z[X]_{\lt v})$. This lies in the next kernel. If $h\le D$, the cost difference is at most $Du$. For $h>D$ the index of $R$ inside the $v$ shifts of $FQ$ is no larger than the index of $M$ inside the $h$ shifts of $F$, by restriction before multiplying. Thus
~~~math
      c_w(R)-B_t(w)\le Du+\ln T_{FQ}(v)-\ln T_F(h).
~~~
For each integer $m\ge2$ the [finite Toeplitz and Hölder estimate](simultaneous-recovery-of-all-binary-collision-multiplicities-at-slow-multipliers.md#a-determinant-estimate-independent-of-the-power-removed) bounds this by
~~~math
    Du+O\left(\frac{\ln T_F(h)+\deg F}m
                         +m(\ln T_Q(2n)+D)\right)
                      \ll n(a+1/m+ma).
~~~
Indeed $\ln T_F(h)\le\ln\det M\le wu$, and $\deg F\le w$. Take $m=\lceil a^{-1/2}\rceil$ to prove (7).

Pad $M_t$ from width $n$ into width $w$ and call it $A$. Its intersection with $R$ lies in the next kernel already at width $n$. The sum $A+R$ lies in the depth-$`t`$ kernel at width $w$. The lattice sum and intersection inequality gives
~~~math
    B_{t+1}(n)+B_t(w)\le c_n(A\cap R)+c_w(A+R)
                            \le B_t(n)+c_w(R).
~~~
For the second inequality the ranks add and $\det(A\cap R)\det(A+R)\le\det A\det R$ by orthogonal projection off the common span. This proves (6) at the original width even though the auxiliary width can depend on the depth. Summing the positive increments now proves the lower bound in (2).

## An Abel polynomial with the repetitions removed

List the strict increases as $t_0<\cdots<t_{J-1}$, in particular $t_0=0$ since the full integer lattice minimizes at depth zero and a coordinate vector is outside the first kernel. More explicitly, cost zero requires full rank and determinant one. Write
~~~math
      b_i=\frac{\ln K_{t_i}}{n\ln2}\quad(0\le i\lt J),\qquad b_J=1,
      \qquad g_{p,x}(z)=\sum_{i=0}^{J-1}(b_{i+1}-b_i)z^i.
~~~
All coefficients are positive and sum to one. The common divisor $G_{t_i}$ has log measure at least $iH_n$ by (5) and the divisibility chain. The Gram–Schmidt estimate and $u> \ln M(G_{t_i})$ give $B_{t_i}(n)\ge n iH_n$, so
~~~math
                 b_i\ge iH_n/u\qquad(0\le i\lt J).                        \tag{8}
~~~
Define $\Psi(H)=\sum_{i\ge1}(1-iH/u)_+$, infinite at zero. At every eligible pair,
~~~math
        \boxed{\displaystyle
          c' a^{-1/2}-1\le g_{p,x}'(1)
                      =\sum_{i=1}^{J-1}(1-b_i)\le\Psi(H_n).}           \tag{9}
~~~
Indeed each coefficient is at most $C\sqrt a$ by (6), so the cumulative mass through the first $\lfloor1/(2C\sqrt a)\rfloor$ coefficients is at most $1/2$. This proves the lower bound, and (8) gives the upper bound. There is no cost in (9) for repeated values of the optimized integer.

For the unweighted counts of actual binary outputs $Y_t$ modulo $(X-x)^t$, the [projected cube upper bound](the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md#counting-the-projected-cube) gives $\ln Y_t\le\ln K_t$. Thus the large contribution from the initial strict increases when $a$ is small also holds for the deficits of these support counts at the same indices. This comparison alone gives no upper bound for the sum over every Hasse depth.

## Recovering the depths of a fixed polynomial

Let $P$ be the monic minimal polynomial of a nontorsion unit of degree $d$, with $H=\ln M(P)\le u$. The proof allows $P$ to vary with $n$ provided
~~~math
                      d\le m=\left\lfloor n/(\ln n)^{10}\right\rfloor .
~~~
Choose an $n$-bit prime with a root $x$ of $\overline P$ of order above $2n^2$. Such primes exist for every large $n$ by the [moving degree prime estimate](the-size-of-the-abel-endpoint-ratio-at-growing-degree.md#one-polynomial-for-the-moving-lower-bound). Excluding order exactly $2n^2$ too has the same polynomial cost there. All the following estimates hold at every such pair.

Let $\lambda_t$ be the minimum of $\ln\det L/h(L)$ over positive rank sublattices of $\Lambda_t(n)$, including $\lambda_0=0$. For $1\le t\le\lceil u/H\rceil$ we claim
~~~math
 \begin{aligned}
      \min(u,tH) &\le B_t(n)/n
                \le \min\{u,tH+O(dt^2\ln n/n)\},
      \\ \min(u,tH) &\le \lambda_t\le tH+O(dt^2\ln n/n).
 \end{aligned}                                                        \tag{10}
~~~
The [degree lower bound](the-first-derivative-to-reach-one-for-an-arbitrary-binary-collision.md#location-of-the-crossing) gives $1/H\ll(\ln n/\ln\ln n)^3$. In particular $dt=o(n)$ and $dt^3\ln n/n=o(1)$ uniformly throughout this range.

For the lower bound every row of $M_t$ is divisible by $P^t$ over the rationals. To prove this it suffices to check an integral basis of lengths at most $ne^u$. Such a basis exists by the quotient bound for the minimizer. In each successive orthogonal quotient take a shortest nonzero vector, primitive there. In quotient rank $r$ it has length at most $\sqrt r e^u$ by Minkowski's convex body theorem on a cube in orthonormal coordinates. After lifting, successively reduce the coefficients along previous Gram–Schmidt vectors in reverse order to absolute values at most $1/2$. All orthogonal lengths are at most $\sqrt n e^u$, giving the stated basis bound.

If a basis row $Z$ has $`l=\mathop{\mathrm{ord}}_P Z<t`$, let $A$ be the Hasse derivative of order $l$ of $Z$. In characteristic zero $A$ is nonzero at every root of $P$, since these roots are simple. Yet $\overline A(x)=0$, so $p$ divides the nonzero resultant of $P,A$. The coefficient one-norm of $A$ is at most $e^u n^{l+3/2}$ by Cauchy–Schwarz and the binomial factors. Multiplying the bounds on its values at the roots of $P$ gives
~~~math
             \ln p\le nH+d\big(u+(l+3/2)\ln n\big)
                        \le nu+o(n)<\ln p.
~~~
This proves divisibility. Consequently every sublattice of $M_t$ has log covolume at least $tH$ times its rank by the same Gram–Schmidt argument as in (4). This gives the lower bound for $B_t(n)/n$. If $\lambda_t\le u$, an attaining lattice lies in $M_t$, since all its orthogonal quotients have log covolume at most $\lambda_t$ times their rank and we can apply the projection argument above. This gives the other lower bound.

For the upper bounds use the $n-dt$ shifts of $P^t$ in $\Lambda_t(n)$. Their log covolume is at most $ntH+O(dt^2\ln n)$. To check this, the [complementary minors formula (4)](a-quadratic-cost-for-repeated-roots-in-binary-return-lattices.md#the-parity-inequality) expresses the squared covolume as the sum of squared maximal minors of the remainder matrix modulo $P^t$. Evaluate the remainder columns at every root $\alpha$ of $P$ with Taylor orders $j=0,\ldots,t-1$. This multiplies absolute maximal minors by $`|\mathop{\mathrm{disc}} P|^{t^2/2}\ge1`$ by the confluent Vandermonde formula. The resulting entries are bounded by $n^j\max(1,|\alpha|)^n$. Hadamard on each minor and at most $n^{dt}$ minors give the asserted log covolume estimate. Comparing with the zero lattice for $B_t$ and dividing by $n-dt$ for $\lambda_t$ proves (10).

## The sharp limiting bounds

Take the maximum over every prime $2^{n-1}<p<2^n$ and eligible $x$ in that interval. Denote the maxima of $J$ and $g_{p,x}'(1)$ by $J_n$ and $D_n$. We have
~~~math
 \begin{aligned}
        \lfloor u/H_m\rfloor&\le J_n\le\lceil u/H_n\rceil,
        \\ \Psi(H_m)-o(1)&\le D_n\le\Psi(H_n).
 \end{aligned}                                                        \tag{11}
~~~
For the lower bounds take $P$ realizing $H_m$, which is below $u$ by the [degree-ten example](one-reversible-pair-for-the-exact-binary-growth-threshold.md). Put $q=\lfloor u/H_m\rfloor$. The error in (10) is $o(H_m)$ uniformly, so the first $q$ increases from depth zero through depth $q$ are strict, both for the cost and for the minimum slope. The first $q$ terms of the derivative sum are consequently bounded below by
~~~math
                   \sum_{i=1}^{q}(1-iH_m/u)
                             -O(dq^3\ln n/n)=\Psi(H_m)-o(1).
~~~
If the last term refers to $b_J=1$ it contributes zero, as does extending the normalized profile by ones. This proves (11).

For any fixed $P$ with $H\le u$, at the reductions above the initial $\lceil u/H\rceil$ increases are all strict for sufficiently large $n$, since the limiting values $\min(u,tH)$ increase strictly up to that depth. The terminal value $B_t(n)=nu$ is exact once $tH\ge u$ by (10) and monotonicity. Taking the supremum over fixed $P$ and using (11) gives
~~~math
       \boxed{\displaystyle
          \lim_{n\to\infty}J_n=\left\lceil\frac u{H_*}\right\rceil,
          \qquad \lim_{n\to\infty}D_n=\Psi(H_*).}                       \tag{12}
~~~
The ceiling is continuous from below, which suffices as the log measures approach the infimum from above. Equation (3) follows. The same limiting count holds for distinct minimum slopes strictly below $u$, including zero. Indeed if $\lambda_t<u$ and $\lambda_{t+1}>\lambda_t$, then $B_{t+1}(n)>B_t(n)$. Otherwise a minimizer at $t+1$ would minimize at $t$ and contain every lattice attaining $\lambda_t$ by the projection argument, in which the strict inequality $\lambda_t<u$ now suffices without the greatest-rank tie rule. This is impossible in the next kernel. The fixed-polynomial calculation supplies the matching lower bound.

Thus one bounded count or one bounded compressed endpoint derivative, uniformly over each of infinitely many width intervals, would suffice for a positive gap. The bounds do not yet establish that uniform estimate.
