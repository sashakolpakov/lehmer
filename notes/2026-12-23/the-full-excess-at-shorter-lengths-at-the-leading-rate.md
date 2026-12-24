# The full excess at shorter lengths at the leading rate

## The range of lengths

Fix positive integers $`r,k,a_1,\ldots,a_r`$. For each $i$ let $`P_i`$ be the minimal polynomial of a nontorsion algebraic unit, of degree $`d_i`$ and log Mahler measure $`H_i`$. Assume no quotient of distinct roots of the same polynomial is a root of unity. Write $`P_{i,t}`$ for the monic polynomial on the $`t`$th powers of its roots. These polynomials are irreducible of degree $`d_i`$ and log measure $`t H_i`$. Assume the $`P_{i,k}`$ are pairwise distinct. Put

~~~math
  F=\prod_i P_{i,k}^{a_i},\qquad H=k\sum_i a_i H_i,
   \qquad d=\sum_i a_i d_i,\qquad X=\tfrac12 J\sum_i a_i^2 d_i .
~~~

As $J\to\infty$, suppose

~~~math
      \ell=\ln J,\qquad h=\frac94\left(\frac{\ell}{J}\right)^3,
      \qquad \ln d_i\sim J,\qquad H_i\sim h .
~~~

Take the remainder modulo $F$ of a polynomial in $n$ positions with independent fair binary digits. Let $S$ be log support, $A$ minus the log largest atom, $b$ minus the log collision probability and $\mathcal H$ Shannon entropy, in nats. Multiplicity $`a_i`$ records derivatives of orders zero through $`a_i-1`$ at the powered unit.

**Theorem.** For every sequence of lengths satisfying

~~~math
               \ln n\sim J,\qquad
               \frac{n}{X(\ell/\ln\ell)^4}\longrightarrow\infty ,
~~~

we have, for each $`\mathcal D\in\{A,b,\mathcal H,S\}`$,

~~~math
                 \boxed{\displaystyle
                     \mathcal D=nH+(1+o(1))X .}                        \tag{1}
~~~

The [earlier joint formula](joint-readings-and-fixed-powers-at-the-leading-rate.md#the-two-conclusions) requires $X=o(nh)$ and simple factors. Here $nH$ can be $o(X)$. In that range the entire leading count comes from the excess, even when the optimizer of the binary kernel has additional nontorsion factors. This is a necessary consequence of the leading-rate hypothesis.

## Reducing to a single shorter width

For any monic unit polynomial $R$ write $`d_R=\deg R`$, $`H_R=\ln M(R)`$ and $`E_R(w)`$ for the log volume of the first $w$ coefficient shifts less $`wH_R`$. We have

~~~math
                      A\le b\le\mathcal H\le S\le nH+X+o(X).         \tag{2}
~~~

For the last bound, use the $d$ rows of remainders of $1,T,\ldots,T^{n-1}$ in the power basis modulo $F$. Evaluate at all roots with normalized derivatives of order $j$ divided by $j!$ for $`0\le j<a_i`$ at each root $z$ of $`P_{i,k}`$. This multiplies the row volume by at least one. Indeed the square evaluation matrix on the first $d$ columns is invertible by divisibility, and the square of its determinant is a nonzero rational algebraic integer by Galois invariance. Each new row has norm at most $`n^{j+1/2}\max(1,|z|)^n`$ by the binomial formula. Hadamard thus bounds the log row volume by $`nH+\tfrac12\sum_i a_i^2 d_i\ln n`$. The [packing bound (5)](joint-readings-and-fixed-powers-at-the-leading-rate.md#covolumes-and-circle-densities) adds only $O(d\ln(2n/d))=o(X)$ by Cauchy–Binet and the initial identity block. This step allows repetitions.

For $u=\ln\sqrt2$ let $B(v)$ minimize $`\ln\det M+u(v-\mathop{\mathrm{rank}}M)`$ over sublattices of the multiples of $F$ in $v$ positions. Then $B(v)-vH$ is nondecreasing. Intersect the minimizing lattice with the last coordinate hyperplane. If the coordinate was active, the rank one orthogonal quotient has length at least $e^H$ by Jensen, since the orthogonal residual is a real multiple of $F$ with nonzero integral leading coefficient. Otherwise shortening saves $u\ge H$.

We claim that

~~~math
                              B(n)\le A+o(X).                         \tag{3}
~~~

Indeed $t=b/n=O(h+X/n)=o(1)$. The [ordinary lattice and peak estimates (1), (9)](../2026-12-21/a-quadratic-bound-for-the-cost-of-binary-collisions-at-every-order.md#the-ordinary-cost-and-the-cost-of-higher-derivatives) give a monic unit multiple $R$ of $F$, $`d_R<n`$, $`H_R\ll t`$, and $`Y=E_R(n-d_R)`$ with

~~~math
    d_R\ln(1/t)\ll Y,\qquad
         A\ge nH_R+(1-o(1))Y-O(nH_R e^{-c/H_R}).
~~~

The exponential error is $o(X)$. If $X/n\ge h$ use $`nH_R\ll X`$, and otherwise use $1/h\gg J$ with $Jh\to0$ and $\ln n\sim J$. Thus $Y=O(X)$ by (2) and $`H_R\ge H`$. The fitting shifts of $R$ give (3) since $`d_R=o(X)`$.

Choose $\omega\to\infty$ sufficiently slowly that $\omega\le\ln\ell$ and

~~~math
      v=\lfloor X\omega (\ell/\ln\ell)^4\rfloor\le n,\qquad
                          s=X/v .
~~~

Then $vH=o(X)$ and $B(v)\le vH+O(X)$ by (2)–(3). By monotonicity it suffices to prove $B(v)\ge(1-o(1))X$.

## Controlling all the extra factors

At widths between $v/2$ and $v$ the greatest-rank optimizers have codimension $O(X)=o(v)$, nonincreasing by nesting under the two shifts. By the [consecutive width argument](a-stable-recurrence-with-few-extra-roots.md#finding-a-stable-pair-of-widths), there is a width $w$ in this range where the optimizer consists of all fitting shifts of an integral multiple $G$ of $F$. With $D=\deg G$, $g=w-D$, we have $D=O(X)$, $g\asymp X/s$ and the log shift volume is $O(X)$. Jensen gives $`H_G\ll s`$, hence both endpoints are units and we normalize to be monic. In particular

~~~math
          E_G(g)\le B(w)\le B(v)\ll X,\qquad
                          D\ll X/\ln(1/s).
~~~

The degree bound follows from $D\ln\lfloor w/D\rfloor\le 2B(w)$ by disjoint power bases. The [degree bound (2) for units](../2026-12-21/a-radial-saving-in-the-powered-discriminant-bound.md#keeping-the-radial-contribution) gives log measure $\gg h$ at every nontorsion factor since its degree is at most $n$, with bounded degrees covered by finiteness. Thus the number $r'$ of distinct positive heights in $G$ satisfies $\ln r'=O(\ell)$.

The [degree estimate (2) by disjoint groups of primes](matching-the-heights-in-disjoint-groups-of-primes.md#the-total-degree) applies. Indeed removing the cyclotomic part leaves a multiple of $F$, and the comparison of excesses there follows by optimality at $`u\ge H_G`$. Take

~~~math
         m=\lfloor c_0\omega^{1/3}\ell/\ln\ell\rfloor .
~~~

Since $\ln m\sim\ln\ell$ and $\ln(1/s)\sim4\ln\ell$, the product $m^3s(1+\ln r'/\ln m)$ is $`O(c_0^3)`$. Choosing $`c_0`$ small gives

~~~math
              D\ll X/(m\ln(1/s))=o(X/\ell).                         \tag{4}
~~~

## Testing the shorter optimizer against the powered lists

Use the [circle pairing and capped optimizer (6)–(8)](joint-readings-and-fixed-powers-at-the-leading-rate.md#covolumes-and-circle-densities). Write $`\mu_R`$ for the folded root measure, $\mathcal B$ for the pairing with kernel $`-\ln|2\sin\pi x|`$ and $`\|z\|^2=\mathcal B(z,z)`$. For the optimizer $z$ of $G$ at width $g$,

~~~math
          g\delta+\tfrac12\|z\|^2\le E_G(g)+D/2,\qquad
                       H_G+\delta\ll s.                             \tag{5}
~~~

Independently take the optimizers $`\nu_i`$ for $`P_i`$ at common auxiliary width $\lfloor d J^6\rfloor$, and write $`\rho_{i,t}`$ for the pushforward under multiplication by $t$. Their errors satisfy $`\delta_i\ll d_i J/(dJ^6)=o(h)`$ by the Vandermonde estimate. For $Z=J/\ell$, $L=\ln Z$, use odd primes $q\le 4Z^2L/3$ and weights $`u_q=3(1-3q/(4Z^2L))/(2Z)`$. Then

~~~math
      \sum u_q\asymp Z,\qquad \sum q u_q\ll Z^3 L,\qquad
                           \sum u_q\ln q\sim J .
~~~

The [cancellation (9)](joint-readings-and-fixed-powers-at-the-leading-rate.md#cancellation-at-the-optimal-density) gives $`\|\nu_i+\sum_q u_q\rho_{i,q}\|^2=o(d_i J)`$ at this auxiliary width. Its hypotheses hold since the log width is asymptotic to $J$ and $dJ=o(dJ^6 h)$. Pushing forward by fixed $k$ multiplies squared norms by at most $k$ by the Fourier formula. Also $`\|\rho_{i,k}\|^2\le(1+o(1))d_i J`$ by testing the capped functional for $`P_{i,k}`$ with $`\rho_{i,k}`$ and using the potential error $`k\delta_i`$ as in the cited argument. Distinct lists at $k$ have cross terms bounded above by $`O_k((d_i+d_j)h)`$ by the resultant comparison. Thus

~~~math
      \left\|\sum_i a_i\sum_q u_q\rho_{i,kq}\right\|^2
                    \le 2X+o(X).                                    \tag{6}
~~~

In each inner sum omit primes with $`P_{i,kq}\mid G`$. If their number is $`l_i`$, then $`l_i d_i\le D`$ by distinct measures. Uniformly $`\|\rho_{i,kq}\|^2\ll d_i J`$ by the same capped test, since $`kq(H_i+\delta_i)=o(1)`$. The total norm omitted for index $i$ is therefore $`O_k(l_i\sqrt{d_i J}/Z)`$. To avoid a loss when $`d_i`$ is very small, simply omit the entire index if $`d_i\lt d\sqrt{D/(d Z)}`$. Such indices cost $o(\sqrt X)$ by the pushed cancellation and $D=o(d Z)$ from (4). For every remaining index $`l_i/Z\le\sqrt{D/(d Z)}=o(1)`$. Write $V$ for the sum retained in (6). We still have $`\|V\|^2\le2X+o(X)`$ and $`\sum_{q\ \mathrm{retained}}u_q\ln q\sim J`$ at every retained index.

For a retained pair the folded resultant inequality and the two potential errors give

~~~math
     \mathcal B(z,\rho_{i,kq})
        \le d_i(H_G+\delta)+Dkq(H_i+\delta_i)-a_i d_i\ln q .
~~~

Indeed $`P_{i,kq}\equiv P_{i,k}\bmod q`$ by Frobenius and $`P_{i,k}^{a_i}\mid G`$, so the absolute resultant is a nonzero multiple of $`q^{a_i d_i}`$. Summing with weights $`a_i u_q`$ gives

~~~math
      \mathcal B(z,V)\le -(2-o(1))X + O(d Zs+D\ell)
                       = -2X+o(X)
~~~

by (4). Cauchy–Schwarz and (6) imply $`\|z\|^2\ge 2X-o(X)`$. Now (5) gives $`B(v)\ge E_G(g)\ge X-o(X)`$, proving (1).
