# The full leading excess at the cubic threshold

## Binary readings at bounded powers

Let $J\to\infty$, $\ell=\ln J$, $Z=J/\ell$ and $h=9/(4Z^3)$. Write $M(R)$ for the Mahler measure of a polynomial $R$. Take a fixed number $r\ge1$ of nontorsion algebraic units $`\alpha_i`$ with minimal polynomials $`P_i`$ of degrees $`b_i`$. Suppose

~~~math
                  \ln b_i\sim J,\qquad \ln M(P_i)\sim h .
~~~

Take bounded positive integers $`k_i`$. Let $`Q_i`$ be the minimal polynomial of $`\beta_i=\alpha_i^{k_i}`$, of degree $`d_i`$, and assume the $`Q_i`$ are pairwise distinct. We allow any root-of-unity quotients among the conjugates. Put $`e_i=b_i/d_i\le k_i`$, so $`\ln M(Q_i)=(k_i/e_i)\ln M(P_i)`$. For positive integer multiplicities $`a_i`$ set

~~~math
   F=\prod_i Q_i^{a_i},\qquad H=\ln M(F),\qquad
   X=\tfrac12 J\sum_i a_i^2d_i,\qquad M=\sum_i a_i,\qquad
   T=\frac{M\ell}{\ln(M\ell)} .
~~~

For a random polynomial $U$ on $n$ positions with independent fair binary coefficients, consider its remainder modulo $F$. Equivalently, read the Taylor coefficients of orders $0$ through $`a_i-1`$ at each $`\beta_i`$. Let $A$ be minus the log largest probability, $b$ minus the log collision probability, $\mathcal H$ Shannon entropy and $S$ log support, all in nats.

**Theorem.** If $M=o(Z^{3/4})$, $\ln n\sim J$ and $n/(XT^3)\to\infty$, then

~~~math
            \boxed{\displaystyle
             \mathcal D=nH+(1+o(1))X
                  \qquad(\mathcal D\in\{A,b,\mathcal H,S\}).}        \tag{1}
~~~

For fixed multiplicities the length condition is $n/[X(\ell/\ln\ell)^3]\to\infty$. The [earlier asymptotic](../2026-12-23/the-full-excess-at-shorter-lengths-at-the-leading-rate.md#the-range-of-lengths) used the fourth power and excluded degree drops. The proof below estimates the degree of the nontorsion part and the energy of the cyclotomic part separately. The leading-rate assumption on the units remains a hypothesis.

## A single shorter width

Write $`d_R=\deg R`$, $`H_R=\ln M(R)`$ and $`E_R(g)`$ for the log volume of the first $g$ coefficient shifts of $R$ less $`gH_R`$. Let $B(u)$ minimize $`\ln\det L+\lambda(u-\mathop{\mathrm{rank}}L)`$ over sublattices of the integer multiples of $F$ on $u$ positions, at $\lambda=\ln\sqrt2$. We use the [shorter-width reduction](../2026-12-23/the-full-excess-at-shorter-lengths-at-the-leading-rate.md#reducing-to-a-single-shorter-width)

~~~math
       A\le b\le\mathcal H\le S\le nH+X+o(X),\qquad B(n)\le A+o(X),
       \qquad B(u)-uH\text{ nondecreasing}.                           \tag{2}
~~~

Here are the uniformity details. The Taylor row of order $j$ at a root $z$ has norm at most $`n^{j+1/2}\max(1,|z|)^n`$. Thus the cited determinant and packing argument gives $`S\le nH+(X/J)\ln n+O(d_F\ln(2n/d_F))`$ since $`\sum_{j<a_i}(j+1/2)=a_i^2/2`$. The packing error is $o(X)$ as $`\ln d_F\sim J`$. The [ordinary peak comparison](../2026-12-21/a-quadratic-bound-for-the-cost-of-binary-collisions-at-every-order.md#the-ordinary-cost-and-the-cost-of-higher-derivatives) is uniform in the polynomial and its multiplicities. For $t=b/n\ll H+X/n=o(1)$ it gives a monic unit multiple $R$ of $F$ with $`H_R\ll t`$, $`Y=E_R(n-d_R)\gg d_R\ln(1/t)`$ and

~~~math
            A\ge nH_R+(1-o(1))Y-O(nH_R e^{-c/H_R}).
~~~

The exponential error is $o(X)$ since either $`nH_R\ll X`$ when $H\le X/n$, or $`H_R\ll H\ll Mh=o(1/J)`$. Hence $Y=O(X)$ and the shifts of $R$ prove the bound for $B(n)$. Monotonicity follows by shortening at the last coordinate, which saves at least $H$ by Jensen on an active coordinate and $\lambda\ge H$ otherwise.

Choose $\omega\to\infty$ slowly enough that $v=\lfloor X\omega T^3\rfloor\le n$ and $vH=o(X)$. Indeed $T^3H\ll M^4 Z^{-3}(\ell/\ln(M\ell))^3=o(1)$, by splitting at $M=\sqrt Z$. Put $s=X/v$. By (2) we have $B(v)=O(X)$ and it suffices to prove $B(v)\ge X-o(X)$.

## Removing only the cyclotomic density

The [consecutive width argument](../2026-12-23/a-stable-recurrence-with-few-extra-roots.md#finding-a-stable-pair-of-widths) gives a width $v/2\le w\le v$ where a greatest-rank minimizer consists of the fitting shifts of a multiple $G$ of $F$. Indeed the codimensions are $O(X)=o(v)$ and nonincreasing there. With $D=\deg G$, $g=w-D\asymp X/s$, Jensen gives $`H_G\ll s`$, so after a change of sign $G$ is monic with unit constant term. Also $`E_G(g)\le B(w)\le B(v)`$ and $D\ll X/\ln(1/s)$ by disjoint power bases.

Write $G=NC$ with $C$ its full cyclotomic part and $f=\deg N$. The [nontorsion estimate (1)](the-total-nontorsion-degree-without-counting-heights.md#a-bound-for-the-entire-nontorsion-part) at ambient width $w$ gives

~~~math
                f\ll Xs^{1/3}/\ln(1/s)=o(X/(M\ell)).                \tag{3}
~~~

For $C$ use the [mixed estimate (2)](../2026-12-23/matching-the-heights-in-disjoint-groups-of-primes.md#the-total-degree). Optimality gives $`E_G(g)\le E_N(g+d_C)`$ by testing the shifts of $N$, since $F\mid N$ and $`\lambda\ge H_G`$. Each nontorsion irreducible factor has log measure $\gg h$ by the [degree bound](../2026-12-21/a-radial-saving-in-the-powered-discriminant-bound.md#keeping-the-radial-contribution), since its degree is at most $n$, with bounded degrees covered by finiteness. Hence the number $r'$ of positive heights has $\ln r'=O(\ell)$. Take $m=\lfloor\sqrt\ell\rfloor$. Since $s\ll(\ln\ell/\ell)^3$, we have $m^3s(1+\ln r'/\ln m)=o(1)$. This gives $`E_C(g)\ll X/m=o(X)`$, hence $`E_C(g+f)=o(X)`$ by concavity.

Use the [circle formulas (4)–(8)](../2026-12-23/joint-readings-and-fixed-powers-at-the-leading-rate.md#covolumes-and-circle-densities) with kernel $`K(x)=-\ln|2\sin\pi x|`$, pairing $`\mathcal B(y,z)=\int(K*y)\,dz`$, squared norm $\mathcal B(y,y)$ and folded root measure $`\mu_R`$. At the same cap $w$ let $`z_G,z_C`$ optimize for $G,C$ at shift widths $g,g+f$, respectively. We have

~~~math
   \tfrac12\|z_G\|^2\le E_G(g)+D/2,\qquad
   \tfrac12\|z_C\|^2\le E_C(g+f)+d_C/2=o(X).
~~~

Take zero data for $C=1$. By [monotonicity at a fixed cap](../2026-12-23/monotone-density-increments-at-all-cyclotomic-orders.md#monotonicity-at-a-fixed-cap), $`z=z_G-z_C`$ is nonnegative with mass $f$ and

~~~math
                  K*(\mu_N-z)\ge -O(s),                              \tag{4}
~~~

since the error for $G$ is at most $`(E_G(g)+D/2)/g`$. Thus a lower bound $`\|z\|^2\ge2X-o(X)`$ suffices.

## Prime tests allowing degree drops

Write $`T_j`$ for pushforward by multiplication by $j$ on the circle. For each $i$ take the optimizer $`\nu_i`$ for $`P_i`$ at shift width $`u_i=\lceil b_i J^6\rceil`$. Its potential error $`\delta_i`$ is $O(J^{-5})=o(h)$ by the Vandermonde bound. Use the weights of the [cancellation calculation (9)](../2026-12-23/joint-readings-and-fixed-powers-at-the-leading-rate.md#cancellation-at-the-optimal-density),

~~~math
          L=\ln Z,\qquad Y=4Z^2L/3,\qquad
          u_q'=\frac{3}{2Z}(1-q/Y)
                        \qquad(q\le Y\text{ an odd prime}).
~~~

For index $i$ remove primes at which taking the $`q`$th power lowers the degree of either $`\alpha_i`$ or $`\beta_i`$. A unit of degree $`b_0`$ has at most $`\log_2 b_0`$ such primes. Indeed at each such prime two conjugates have quotient of order $q$. Raising both to a product of other primes preserves this property. Applying the distinct bad primes successively therefore lowers the degree by a factor of at least two at each step.

Call the remaining set $`\mathcal P_i`$. Removing $O(J)=o(Z^2)$ primes changes each of the four prime sums in the cited calculation by a vanishing relative amount. In particular $`\sum_{\mathcal P_i}u_q'\ln q\sim J`$. The proof there uses degree preservation only for the tested primes. Explicitly, putting $`U_j=\sum_{\mathcal P_i}q^j u_q'`$ for $j=0,1$, the squared norm of $`\nu_i+\sum_{\mathcal P_i}u_q'T_q\nu_i`$ divided by $`b_iJ`$ is at most

~~~math
    1+\sum_{\mathcal P_i}(u_q')^2
       +\frac{2(H_{P_i}+\delta_i)}{J}(1+U_0)(1+U_1)
       -\frac2J\sum_{\mathcal P_i}u_q'\ln q+o(1)=o(1).
~~~

The terms tend to $1,1/2,1/2,-2$, respectively. Put $`\sigma_i=T_{k_i}\nu_i/e_i`$. Pushing the cancellation forward and dividing by $`e_i`$ gives

~~~math
         \left\|\sigma_i+\sum_{q\in\mathcal P_i}u_q'T_q\sigma_i\right\|^2
                              =o(d_iJ),                              \tag{5}
~~~

since $`\|T_j y\|^2\le j\|y\|^2`$ by Fourier expansion. The folded measure pushes to $`e_i\mu_{Q_i}`$, so $`\sigma_i`$ has mass $`d_i`$ and error $`\delta_i'=k_i\delta_i/e_i=o(h)`$ for $`Q_i`$. Its cap is at most $`(u_i+b_i)/e_i\le u_i+d_i`$. Testing the capped functional at width $`u_i`$ gives $`\|\sigma_i\|^2\le(1+o(1))d_iJ`$ by the Vandermonde estimate. Likewise $`T_q\sigma_i`$ has error $`q\delta_i'`$ and squared norm $`O(d_iJ)`$ for the minimal polynomial $`Q_{i,q}`$ of $`\beta_i^q`$, as $Yh=o(1)$.

Distinct $`Q_i`$ give $`\mathcal B(\sigma_i,\sigma_j)\le O((d_i+d_j)h)`$ by the folded resultant bound. The summed cross terms with weights $`a_i a_j`$ cost at most $`O(d_F M h)=o(X)`$. Since $r$ is fixed, (5) therefore gives

~~~math
          \left\|\sum_i a_i\sum_{q\in\mathcal P_i}u_q'T_q\sigma_i\right\|^2
                           \le 2X+o(X).
~~~

Delete from each inner sum primes with $`Q_{i,q}\mid N`$. Their number $`l_i`$ satisfies $`d_i l_i\le f`$ since their log measures are distinct. The squared norm of the deleted inner sum is $`O(d_iJ l_i/Z^2)`$. Indeed the diagonals satisfy this bound, and each unweighted off-diagonal pairing is at most $`O(d_iYh)=O(d_iJ/Z^2)`$ by the resultant bound, with $`l_i=O(Z^2)`$. The total discarded norm is therefore at most $O(M\sqrt{fJ}/Z)=o(\sqrt X)$ by (3) and $M=o(Z)$. Denote the retained sum by $V$. We still have $`\|V\|^2\le2X+o(X)`$.

For a retained pair, (4) and the folded resultant bound give

~~~math
  \mathcal B(z,T_q\sigma_i)
       \le O(d_i s)+f q(H_{Q_i}+\delta_i')-a_i d_i\ln q .
~~~

Indeed $`Q_{i,q}\equiv Q_i\bmod q`$ by Frobenius, so the resultant with $`Q_i^{a_i}\mid N`$ is divisible by $`q^{a_i d_i}`$. The loss from deletions in the weighted logarithm term is $`O((\ell/Z)\sum_i a_i^2 d_i l_i)=O(M^2 f\ell/Z)=o(X)`$. Summing the last bound with weights $`a_i u_q'`$ yields

~~~math
        \mathcal B(z,V)\le -2X+o(X)+O(d_F Zs+f M\ell)=-2X+o(X).
~~~

Cauchy–Schwarz proves $`\|z\|^2\ge2X-o(X)`$, completing (1).

## At a prime

Suppose $`Q_i(x_i)=0`$ in $`\mathbb F_p`$ for every $i$, and

~~~math
                \max_i\{nH_{Q_i}+a_i d_i\ln n\}<\ln p .              \tag{6}
~~~

Then (1) holds unchanged for the joint finite readings

~~~math
           \left(\sum_{j=t}^{n-1}\binom jt U_j x_i^{j-t}
                            \right)_{1\le i\le r,\ 0\le t\lt a_i},
              \qquad U(W)=\sum_{j=0}^{n-1} U_j W^j .
~~~

In fact the partitions of binary words agree exactly. Divisibility of a difference by $F$ gives equality of all the displayed Hasse derivatives after reduction. Conversely if $`Q_i^{a_i}`$ fails to divide the difference, some Taylor coefficient of order $`t<a_i`$ at $`\beta_i`$ is nonzero. Its absolute algebraic norm is at most $`e^{nH_{Q_i}} n^{(t+1)d_i}<p`$ by the binomial formula. Vanishing at $`x_i`$ would make that nonzero norm divisible by $p$.

If all $`\alpha_i`$ equal a single unit $\alpha$, any root $x$ of its minimal polynomial modulo $p$ gives the simultaneous choices $`x_i=x^{k_i}`$. For the ordinary subset sums at one multiplier, take $`r=k_1=a_1=1`$. Under (6), $`\ln n\sim\ln d_1`$ and $`n/[d_1\ln d_1(\ell/\ln\ell)^3]\to\infty`$, the log count is $`nH_{P_1}+(1+o(1))d_1\ln d_1/2`$ whenever the stated leading-rate hypothesis holds.
