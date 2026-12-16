# Binary word fibers at an expanding factor of a bounded relation

Let $p$ be prime and $x\in\mathbb F_p^\times$. Suppose $Q\in\mathbb Z[T]$ is primitive and irreducible, $Q(x)=0\bmod p$, and every complex root of $Q$ has modulus strictly greater than one. Let $d$ be its degree, $A$ the magnitude of its leading coefficient and $K=|Q(0)|$. Thus $K>A\ge1$. Take any nonzero integer polynomial $R$ divisible by $Q$, and set $J=\|R\|_1$. The degree of $R$ is unrestricted.

For every integer $t\ge1$ and every $y\in\mathbb F_p$, there is an absolute $C$ such that

~~~math
 \#\left\{\eta\in\{0,1\}^t:\sum_{i<t}\eta_i x^i=y\right\}
 \ \le\ \max\left(1,\frac{K^{t+1}}{Ap}\right)
       \exp\!\left(Cd\ln(2+J\sqrt{t/d})\right).                    \tag{1}
~~~

Write $n=\lceil\log_2p\rceil$. With $J$ bounded and $d=o(n)$, the largest probability of a fair binary endpoint at width $n$ is at most $p^{-\ln2/\ln K+o(1)}$. There are at least $p^{\ln2/\ln K-o(1)}$ distinct endpoints. Indeed $K\le M(R)\le J$, and at $t=\lceil\log_Kp\rceil$ the right side of (1) is $\exp(o(n))$. The remaining independent digits can only decrease the largest atom. If $K=2$ this gives $p^{1-o(1)}$ endpoints at every such prime. The conclusions also apply when all the roots of $Q$ are inside the unit disk and nonzero, on reversing the polynomials and using $x^{-1}$. Reversal of the bits and multiplication by $x^{n-1}$ preserve fiber sizes.

## One-sided averages with composite denominators

In particular suppose

~~~math
             B=\sum_{i=1}^b c_i x^i,\qquad
             0<\sum_i|c_i|\le B,\qquad c_b\ne0.
~~~

Use a primitive equation, dividing the coefficients by their common gcd when that gcd is invertible modulo $p$. Assume $\sum|c_i|<B$, or that $x^i\ne\operatorname{sgn}(c_i)$ for at least one occupied site. The polynomial $R=B-\sum_i c_i T^i$ has no roots in the open unit disk. Each root on the circle forces $\sum|c_i|=B$ and $T^i=\operatorname{sgn}(c_i)$ at every occupied site, by equality in the triangle inequality. Its minimal polynomial divides every such $T^i-\operatorname{sgn}(c_i)$ in $\mathbb Z[T]$. Therefore a nondegenerate scalar root lies on an expanding irreducible factor $Q$. Since $K$ divides $B$ and $J\le2B$, for any fixed $B$ and $b=o(n)$ the original support is at least $p^{\ln2/\ln B-o(1)}$. One may instead use the actual $K$ and $d$ at a chosen expanding factor, including when $b$ is large. This extends the earlier bound at prime $B$ with $|c_b|=1$. [Prime-denominator bound](nearly-full-binary-entropy-at-every-short-midpoint-of-powers.md)

For example, take $4=3x^b+x^a$ with $0<a<b=o(n)$ and $x^a,x^b$ not both one. Every such prime has at least $p^{1/2-o(1)}$ binary endpoints and largest endpoint probability at most $p^{-1/2+o(1)}$. Here the factor obtained after removing $T^{\gcd(a,b)}-1$ is irreducible. The indicated roots of unity are simple by differentiation. The remaining factors all have constant magnitude strictly above their leading magnitude, while their leading magnitudes multiply to $3$ and their constant magnitudes multiply to $4$. The factor with leading magnitude $3$ must use the entire constant magnitude $4$.

## A Hilbert norm for inverse powers

Fix a root $\alpha$ of $Q$ and put $E=\mathbb R\otimes_{\mathbb Q}\mathbb Q(\alpha)$. Write $a_j=1/\alpha_j$ for the reciprocal conjugates. Give any element of $E$ the norm of the smallest square-summable coefficient sequence $(h_\ell)_{\ell\ge0}$ whose power series has the prescribed element's values at the $d$ nodes $a_j$. Here the variable $z$ represents $\alpha^{-1}$, so a polynomial $h$ represents $h(\alpha^{-1})$. Evaluation at the nodes is continuous by Cauchy–Schwarz, and has rank $d$ by Vandermonde interpolation. Minimum norm is orthogonal projection off its closed kernel. For conjugation-symmetric data the unique minimum-norm interpolant has real coefficients. Consequently this construction gives a real Euclidean norm of dimension $d$. Multiplication by $\alpha^{-1}$ has norm at most one, since multiplying an interpolant by $z$ preserves its coefficient norm and interpolates the new values. For every binary word $W$ of length $t$, the vector $\alpha^{-t}W(\alpha)$ has norm at most $\sqrt t$ by its literal reversed polynomial in $z$.

The evaluation Gram matrix in the complexified space is $G_{ij}=(1-a_i\overline{a_j})^{-1}$ by summing the geometric series. Let $V_{ij}=a_i^{j-1}$. Thus the Gram matrix of the real basis $1,\alpha^{-1},\ldots,\alpha^{-(d-1)}$ is $V^*G^{-1}V$. This follows from the least-norm interpolation formula for a surjective operator $F$, namely $F^*(FF^*)^{-1}$. Put $Q^*(T)=T^dQ(1/T)$. The Cauchy determinant and the resultant product yield

~~~math
 \det(V^*G^{-1}V)=\prod_{i,j}(1-a_i\overline{a_j})
                 =\frac{|\operatorname{Res}(Q,Q^*)|}{K^{2d}}.          \tag{2}
~~~

Indeed $\det G=|\det V|^2/\prod_{i,j}(1-a_i\overline{a_j})$. In the resultant, $Q^*(\alpha_i)=Q(0)\prod_j(\alpha_i-a_j)$ and $\prod_i|\alpha_i|=K/A$. Factoring $\alpha_i$ from each difference gives the denominator in (2), using invariance of the nodes under complex conjugation. The resultant is a nonzero integer because the two root sets are on opposite sides of the circle.

## The finite word module at a nonmonic polynomial

Put $M_u=\sum_{0\le h<u}\mathbb Z\alpha^h$. For $u\ge d$ it is a full lattice. Multiplication by $\alpha^{d-1}$ carries the negative-power basis in (2) onto a basis of $M_d$ in reverse order. The absolute determinant of multiplication by $\alpha$ is $K/A$. For $u\ge d$ the order of $\alpha^u$ modulo $M_u$ is exactly $A$. Multiplication of $Q$ by $T^{u-d}$ gives the upper bound. Conversely an integer polynomial of degree $u$ with root $\alpha$ is divisible by $Q$ over $\mathbb Z$ by primitivity and Gauss's lemma, so its leading coefficient is divisible by $A$. Hence

~~~math
   \det M_d=\frac{\sqrt{|\operatorname{Res}(Q,Q^*)|}}{K A^{d-1}},
      \qquad \det M_t=A^{-(t-d)}\det M_d\quad(t\ge d).
~~~

Evaluation at $x$ gives a well-defined map $M_t\to\mathbb F_p$ by the same integer divisibility, surjective on constants. Its kernel $L_t$ has index $p$. For $\Lambda=\alpha^{-t}L_t$ this gives the exact covolume

~~~math
      \det\Lambda=p K^{-t}\frac A K\sqrt{|\operatorname{Res}(Q,Q^*)|}.
                                                                        \tag{3}
~~~

## Integral multipliers with bounded norm

For $F=\sum f_iT^i$ and integer $h$ define the upper section $S_h^F=\sum_{i\ge h} f_iT^{i-h}$. At $\alpha$, any section of $Q$ with $h\le0$ vanishes. For $1\le h\le d$ and $0\le i<t$, the product $\alpha^i S_h^Q(\alpha)$ is an integer combination of the powers in $M_t$ when $t\ge d$. If $i<h$ use the upper section itself, of resulting degree at most $d-1$. If $i\ge h$ use $-\sum_{j<h}q_j\alpha^{j+i-h}$ from the lower terms of $Q$. Both identities remain true at $x$. It follows that these sections preserve $M_t$ and $L_t$.

Write $R=QU$ over $\mathbb Z[T]$. Each $S_j^R(\alpha)=\sum_\ell u_\ell S_{j-\ell}^Q(\alpha)$ is an integral combination of the preceding multipliers. Hence it preserves $\Lambda$ as well, since it commutes with $\alpha^{-t}$. For $1\le j\le\deg R$ we also have the lower expression $S_j^R(\alpha)=-\sum_{i<j} r_i\alpha^{i-j}$, so its operator norm is at most $J$ in the interpolation metric. These sections span $\mathbb Q(\alpha)$ over $\mathbb Q$, since before evaluation they have consecutive degrees $0,\ldots,\deg R-1$ and nonzero leading coefficients.

Let $\lambda$ be the minimum, over all positive-rank sublattices of $\Lambda$, of their covolumes raised to the reciprocal rank. The minimum is attained by discreteness of the exterior power lattices. The section multipliers imply $\det\Lambda\le(J\lambda)^d$. To see this, take a minimizing rank-$k$ lattice $\Gamma_0$ and successively add its images under the sections to the current span, starting from zero. They eventually span $E$ since a nonzero element of $\Gamma_0$ is a field element and the sections span the field. If an image adds $l$ dimensions, its projection away from the previous span has a primitive kernel of rank $k-l$ in $\Gamma_0$ by rationality relative to $\Lambda$. That kernel has covolume at least $\lambda^{k-l}$ in its span, with the rank-zero convention one. Projecting $\Gamma_0$ off this kernel leaves covolume at most $\lambda^l$. The map on that complement has operator norm at most $J$, so a basis extension gives $l$ new lattice vectors with projected volume at most $(J\lambda)^l$. Multiplication over the steps constructs a full-rank sublattice of determinant at most $(J\lambda)^d$. [Integral multiplier flag argument](nearly-full-binary-entropy-at-every-short-midpoint-of-powers.md#the-lattice-in-a-single-endpoint-fiber)

## Counting one fiber

Set $b_0=\max(1,(K^{t+1}/(Ap))^{1/d})$. Equation (3) and the flag bound show that $\Gamma=J b_0\Lambda$ is weakly stable, meaning every positive-rank sublattice has covolume at least one. Its Gaussian mass $\rho_s(\Gamma)=\sum_{v\in\Gamma}e^{-\pi\|v\|^2/s^2}$ is at most $(1-e^{-1/(2es^2)})^{-d}$. Poisson summation gives $\rho_{b_0s}(\Gamma+v)\le\rho_{b_0s}(\Gamma)\le b_0^d\rho_s(\Gamma)$ at every translate. The last inequality follows by comparing the two dual Gaussian sums termwise. [Letwin, Reis and Rothvoss, Corollary 4.4](https://arxiv.org/html/2610.29238v2#S4.SS4)

Distinct binary words have distinct native values, since trimming the initial zero coefficients from their nonzero difference gives constant coefficient $\pm1$, indivisible by $K$. The normalized native words in a single modular fiber lie in a translate of $\Lambda$ and have norm at most $\sqrt t$. After scaling by $Jb_0$, count the points by the Gaussian mass at scale $b_0s$, where $s=\max(1,J\sqrt{t/d})$. Every such point contributes at least $e^{-\pi d}$. The preceding inequalities give (1). For $t<d$ the bound follows directly from $2^t\le2^d$ on increasing the absolute constant.

The same counting proof permits letters from $\{0,\ldots,q-1\}$ for $2\le q\le K$. A trimmed difference has nonzero constant coefficient of magnitude below $K$, and the interpolation radius becomes $(q-1)\sqrt t$. Thus (1) holds with $J$ in its logarithm replaced by $(q-1)J$. Taking $q=K$ gives $p^{1-o(1)}$ endpoints at width $\lceil\log_Kp\rceil$ when $J$ is bounded and $d=o(n)$.

## Nonreciprocal factors with roots on both sides of the circle

More generally, take any primitive irreducible $Q$ with nonzero constant coefficient and $\operatorname{Res}(Q,Q^*)\ne0$. This covers all nonreciprocal irreducible polynomials with nonzero constant coefficient. Put $M=M(Q)=A\prod_j\max(1,|\alpha_j|)$. For any one scalar endpoint, the number of **distinct values in $\mathbb Q(\alpha)$** of length-$t$ binary words reducing to that endpoint obeys (1) with $K$ replaced by $M$. In particular the support over $\mathbb F_p$ is at least the support over $\mathbb Q(\alpha)$ divided by this bound, and the modular maximum endpoint probability is at most the native maximum multiplied by the bound. If $A>1$ or $|Q(0)|>1$, all the native binary values are distinct, since a trimmed difference has both extreme coefficients of magnitude one. Thus bounded $J$ and $d=o(n)$ give $p^{\ln2/\ln M-o(1)}$ original binary endpoints at every such scalar root of a nonunit. Here $2\le M\le J$.

There are no unit-circle conjugates, since one would also be a root of $Q^*$. Write $I$ and $O$ for the interior and exterior conjugates. Use the orthogonal sum of the interpolating spaces on the nodes $\alpha_i$ for $i\in I$ and $1/\alpha_i$ for $i\in O$. Normalize the word by the real linear operator $D$ which is the identity on the interior evaluations and multiplies an exterior evaluation at $\alpha_i$ by $\alpha_i^{-t}$. The two components have squared norm at most $t$ each, using the original and reversed coefficient strings. Each upper section of $R$ has operator norm at most $J$ on both components, by its ordinary polynomial on the interior part and its expression in negative powers on the exterior part. The preservation of $M_t,L_t$ still holds, and $D$ commutes with the sections. The flag argument applies to $D L_t$ because the section images of $D\gamma$, for nonzero $\gamma\in L_t$, span the image under $D$ of the entire field span.

For the covolume computation set $w_i=\alpha_i$ on $I$ and $w_i=1/\overline{\alpha_i}$ on $O$. Using the conjugate reciprocal for the latter nodes permutes their set. In the ordinary power basis, interpolation now has two independent Gram matrices, one on each set of nodes, and the evaluation determinant is still the Vandermonde on all the $\alpha_i$. Taking the ratio as in (2) gives

~~~math
 \det M_d=(M/A)^{d-1}
       \left(\prod_{i,j}|1-w_i\overline{w_j}|\right)^{1/2}.             \tag{4}
~~~

Indeed the interior Vandermonde cancels, the exterior Vandermonde divided by the one on the reciprocal nodes contributes $\prod_{i\in O}|\alpha_i|^{|O|-1}$, and the remaining cross factor is $\prod_{i\in I,j\in O}|\alpha_i-\alpha_j|$. Writing each such distance as $|\alpha_j|\,|1-w_i\overline{w_j}|$ yields (4).

In $|\operatorname{Res}(Q,Q^*)|/M^{2d}$ the factors with both indices on the same side are again $|1-w_i\overline{w_j}|$. The mixed factors are $|w_i-w_j|$. This follows by dividing each $|1-\alpha_i\overline{\alpha_j}|$ by $\max(1,|\alpha_i|)\max(1,|\alpha_j|)$. For mixed indices use

~~~math
      |1-u\overline v|^2-|u-v|^2=(1-|u|^2)(1-|v|^2)>0 .
~~~

It follows that $\det M_d\ge\sqrt{|\operatorname{Res}(Q,Q^*)|}/(A^{d-1}M)$. Since $|\det D|=(M/A)^{-t}$, the same index calculation gives

~~~math
          \det(DL_t)\ge pM^{-t}(A/M)\sqrt{|\operatorname{Res}(Q,Q^*)|}.
~~~

The Gaussian count with radius $\sqrt{2t}$ now proves the asserted fiber bound. More precisely, for any collection of binary words of Hamming weight at most $m$ the radius is at most $\sqrt{2m}$, giving $\sqrt{m/d}$ in place of $\sqrt{t/d}$ inside the logarithm. This includes all binary assignments on any prescribed $m$ sites in $[0,t)$ and the entire weight-$m$ layer. The prefactor still uses the span $t$. For the expanding case the radius is $\sqrt m$ and the same improvement holds. The mixed-conjugate argument requires the nonzero resultant. It leaves the reciprocal unit case of the uniform growth problem open.
