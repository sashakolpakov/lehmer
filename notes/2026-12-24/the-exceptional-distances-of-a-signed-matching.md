# The exceptional distances of a signed matching

## A lower bound uniform over disjoint pairs

Let $\alpha$ be a nontorsion algebraic unit of degree $d$ with log Mahler measure $H\to0$. Take any $m$ disjoint pairs of nonnegative integer positions $`a_i,a_i+g_i`$, with $`g_i>0`$, and signs $`\sigma_i=\pm1`$. Take bits $`b_i`$ uniformly subject to $h$ independent affine equations over $`\mathbb F_2`$. Put

~~~math
      Y=\sum_{i=1}^m b_i\alpha^{a_i}(1+\sigma_i\alpha^{g_i}),
      \qquad R=-\ln\max_y\Pr(Y=y).
~~~

The sign $+1$ gives equal bits at the two sites, and $-1$ gives complementary bits up to a fixed translation. Either bit may also be complemented by changing the affine equations and the sign convention. Then

~~~math
                 \boxed{R\ge (1-o(1))(m-4h)_+H^{3/2}.}             \tag{1}
~~~

The error is uniform in the positions, matching and equations. At the [retained near-minimizers of vanishing rate](independent-binary-readings-at-many-powers-of-one-multiplier.md#the-cost-of-the-powered-factors) the same estimate holds modulo the original prime for any pairs among the first $n$ sites. Indeed all binary equalities lift and $H\sim S/n$, where $S$ is the log number of unrestricted ordinary sums. For a perfect matching with $h=o(n)$ this gives at least $(1/2-o(1))S\sqrt{S/n}$ nats. It still allows $R=o(S)$.

There is a single list of exceptional signed distances, independent of the matching. For every $`0<\eta<1`$ this list has size at most

~~~math
                   \frac{(1-\eta)^{-2}-1}{e^{2H}-1}.                \tag{2}
~~~

All but at most $4h+(2+o(1))R/(H\eta)$ of the pairs have their type $`(g_i,\sigma_i)`$ on this list. At most one sign is listed per distance. We give the list and two stronger bounds below.

## The cost of observing one direction

In the real coefficient space $`\ell^2(\mathbb N_0)`$ let $\Pi$ be the orthogonal projection onto the span of the real and imaginary parts of $`(z^k)_{k\ge0}`$ for the conjugates $z$ of $\alpha$ inside the unit disk. Put

~~~math
      A=e^{2H}-1,\qquad a=1-e^{-2H},\qquad
      u_k=\Pi e_k/\sqrt a,\qquad x_k=\|u_k\|^2,\qquad
      v_k=\langle u_0,u_k\rangle ,
~~~

with $`e_k`$ the coordinate unit vectors. On the projection space let $T$ denote the compressed forward shift. The [projection identities (4)](../2026-12-19/all-orders-decay-of-the-sparse-return-pressure.md#projection-identities-at-arbitrary-multiplicity) give

~~~math
      x_0=1,\qquad u_k=T^ku_0,\qquad x_{k-1}-x_k=A v_k^2
                                      \quad(k\ge1).                 \tag{3}
~~~

We need the same identity for arbitrary vectors $w$ in this space,

~~~math
      \sum_{\ell\ge1}|\langle u_0,T^\ell w\rangle|^2
                                  \le A^{-1}\|w\|^2 .               \tag{4}
~~~

Indeed in the Hardy space the orthogonal complement consists of multiples of the finite Blaschke product $B$ of the contracting roots, normalized by $B(0)=e^{-H}$. It is forward invariant, so compressing powers agrees with powering the compression. For any $f$ in the projection space the forward shift $zf$ is orthogonal to $zB$ times the Hardy space. Thus $zf=Tf+cB$ for a scalar $c$. This gives $`\|f\|^2-\|Tf\|^2=|c|^2`$ and $(Tf)(0)=-ce^{-H}$. Since $`\langle u_0,Tf\rangle=(Tf)(0)/\sqrt a`$, summation over $f=T^{\ell-1}w$ proves (4).

## From the projection to the largest atom

For a type $(g,\sigma)$ put

~~~math
       w=u_0+\sigma u_g,\qquad p=1+\sigma v_g,\qquad
       \delta=\|w\|^2,\qquad d_g=1-x_g .
~~~

Thus $`2p=\delta+d_g`$ and $`0<p\le2`$ by (3) and $`v_g^2\le x_g`$. Use subscripts $i$ on $w,p,\delta$ for the data of the pairs. We show that there is a subset $J$ of at least $`(m-4h)_+`$ pairs such that

~~~math
 \boxed{\begin{aligned}
           R&\ge (1-o(1))H\max\left\{\frac12\sum_{i\in J}p_i,\quad
                                                   \sum_{i\in J} d_{g_i}\right\},
           \\ R&\ge (1-o(1))H
                \max_{g,\sigma}\#\{i\in J:(g_i,\sigma_i)=(g,\sigma)\}.
 \end{aligned}}                                                      \tag{5}
~~~

The empty set gives trivial estimates. Let $`c_i`$ be the integral power-basis column of $`\alpha^{a_i}(1+\sigma_i\alpha^{g_i})`$. Apply the [selection of sites (5)–(6)](../2026-12-22/the-cost-of-a-full-signing-after-arbitrary-parity-tests.md#finding-the-sites-on-which-the-checks-are-spread-out) at exponent four to the $h$ checks. After conditioning on the outside bits the [Fourier bound](../2026-12-22/the-cost-of-a-full-signing-after-arbitrary-parity-tests.md#fourier-inversion-on-the-affine-space) applies on the selected $J$, uniformly in the conditioning. Those steps only require integral columns and Haar measure on the character torus. Indeed passing to signs just doubles the sum up to translation, and multiplication by four preserves Haar probability. Using $`1-\cos(2\pi t)\ge8\|t\|_{\mathbb R/\mathbb Z}^2`$ gives

~~~math
       e^{-R}\le \int_{\mathbb T^d}\exp\left(
                -\tfrac12\sum_{i\in J}\|c_i^{\mathsf T}y\|_{\mathbb R/\mathbb Z}^2
                                                        \right)dy .
~~~

For any ordering of these columns, the [truncated Gaussian comparison (1)](../2026-12-20/a-truncated-gaussian-bound-for-each-new-phase-and-ordinary-binary-atoms.md#a-bound-for-every-ordering-of-an-integer-list) gives

~~~math
        R\ge\sum_{i\in J}\Phi_{1/2}\left(\tfrac12\ln(1+\lambda_i)\right),
~~~

where $`\lambda_i`$ is the minimum squared coefficient norm of a real expression in earlier columns, infinite if none exists. Here $`\Phi_{1/2}`$ is increasing and $`\Phi_{1/2}(r)\sim r`$ at zero. The same bound holds on any subset of $J$ by dropping factors in the integral. For a single type the common nonzero factor $1+\sigma\alpha^g$ cancels in every real column relation by invertibility of its multiplication matrix. In increasing exponent order, the half log increments for the remaining powers are at least $H$ by [monic orthogonalization](../2026-12-20/a-truncated-gaussian-bound-for-each-new-phase-and-ordinary-binary-atoms.md#ordinary-powers-and-their-largest-fiber), since omitting predecessors cannot decrease an increment. This gives the second bound of (5).

For the first bound, order all columns of $J$ by **decreasing** $`a_i`$. In a real column relation expressing $`c_i`$, divide by $`\alpha^{a_i}`$ and apply the projection to the coefficient polynomials. This is legitimate because equality in the real power basis means that the polynomial difference vanishes at every conjugate. All exponents after division are nonnegative. After normalization the target is $`w_i`$ and the predecessors are $`T^{a_j-a_i}w_j`$ for $`a_j>a_i`$. Test against $`u_0`$ to get

~~~math
       \lambda_i\ge p_i^2/B_i,\qquad
       B_i=\sum_{\substack{j\in J\\a_j>a_i}}
                       |\langle u_0,T^{a_j-a_i}w_j\rangle|^2 ,
       \qquad
       \sum_{i\in J}B_i\le A^{-1}\sum_{j\in J}\delta_j .              \tag{6}
~~~

The last inequality uses (4) since for each $j$ the positive differences are distinct. A zero denominator means an infinite lower bound.

Put $u=\sqrt H$. Uniformly for $z\in[0,\infty]$ one has
$`\Phi_{1/2}(\tfrac12\ln(1+z))\ge(1-o(1))z/(2(1+z/u))`$ by using $\min(z,u)$ and the asymptotic at zero. Thus with $`P=\sum_{i\in J}p_i`$ and $`D=\sum_{i\in J}\delta_i`$, Cauchy–Schwarz gives

~~~math
          R\ge\frac{1-o(1)}2\sum_{i\in J}
                      \frac{p_i^2}{B_i+p_i^2/u}
            \ge (1-o(1))H\,\frac{P^2}{D+2AP/u} .
~~~

Here $`p_i^2\le2p_i`$ and $A\sim2H$. The last quotient is at least $(1-o(1))P/2$ since $D\le2P$. It is also at least $2P-D-2AP/u$ by the square inequality. The maximum of these bounds is at least $(1-o(1))\max(P/2,2P-D)$ since $A/u=o(1)$. This proves (5).

## Counting and using the exceptional distances

List exactly the types with $`1+\sigma v_g\le\eta`$. Then $`|v_g|\ge1-\eta`$, and at most one sign is possible. At the $`k`$th such distance in increasing order, (3) gives

~~~math
             1-x_g\ge k A(1-\eta)^2,\qquad x_g\ge(1-\eta)^2 .
~~~

This proves (2). The exceptional-pair assertion follows from (5) on discarding the pairs outside $J$.

One also has $`g\ll\sqrt\eta\,d/H`$ on the list for $\eta\le1/8$. Indeed $`\|T^gu_0+\sigma u_0\|\le\sqrt{2\eta}`$, so contraction gives $`\|T^{kg}u_0-(-\sigma)^ku_0\|\le k\sqrt{2\eta}`$. Take $k=\lfloor1/(2\sqrt{2\eta})\rfloor$. Then $`x_{kg}\ge1/4`$, the sequence is decreasing, and $`\sum_{j\ge0}x_j=\mathop{\mathrm{rank}}(\Pi)/a\le d/a`$. This gives the stated bound.

Finally write $`N=|J|>0`$. To prove (1) it suffices to treat $R\le NH^{3/2}$. Take $\eta=H^{1/4}$. By (5) there are $M=(1-o(1))N$ pairs of $J$ on the list. Each listed type occurs at most $`B_*=(1+o(1))R/H`$ times in $J$. Ordering the $M$ pairs by their listed distance, the $`i`$th pair has list index at least $`i/B_*`$. Hence

~~~math
        \sum_{i\in J} d_{g_i}
           \ge A(1-\eta)^2\,\frac{M(M+1)}{2B_*}
           \ge (1-o(1))\frac{H^2N^2}{R}.
~~~

By (5) this implies $R^2\ge(1-o(1))H^3N^2$, as required.
