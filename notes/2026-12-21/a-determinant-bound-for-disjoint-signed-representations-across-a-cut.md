# A determinant bound for disjoint signed representations across a cut

## The cost of requiring many representations

Use a sequence of prime inputs in [the first prefix theorem](the-first-binary-prefix-at-three-halves-of-the-final-rate.md#the-regular-indices) satisfying its condition (3). Thus $n$ is the bit length of $p$, the order of $x$ is at least $n$, and $n^{-1}\ln|S_n|\sim h_n\to0$ for the ordinary binary sums. Use the same first crossing $w$, unit polynomial $P$, degree $d$, log measure $H$ and $L=\ln(1/H)$. Put $r=\lfloor w/2\rfloor$.

Let $J_q$ count the residues $z$ that have $q$ signed representations in each of $[0,r)$ and $[r,2r)$, with all $2q$ supports disjoint. Each digit is in $`\{-1,0,1\}`$. The supports may depend on $z$, and we include zero using empty supports. This count dominates the [colored intersection](a-fixed-number-of-colors-on-two-adjacent-binary-blocks.md) for every coloring, even the union of the intersections over all colorings.

**Theorem.** For a monic unit polynomial $G$ of degree $D<r$, write $f_G(s)$ for the log volume of its first $s$ coefficient shifts and put

~~~math
         T_G=2f_G(r-D)-f_G(2r-D).
~~~

For the original polynomial $P$ and all integers $1\le q\le 1/H$ simultaneously,

~~~math
       \boxed{\displaystyle
         \ln J_q\le T_P+\frac d2\ln\frac{r}{dq^2}+O(d).}               \tag{1}
~~~

Thus $\ln J_q\ge T_P-O(d)$ requires $q\ll\sqrt{r/d}$. The disjointness saves $d\ln q$ over the bound at one representation, with a uniform $O(d)$ error. There is no assumption that all signed equalities lift to the unit.

For example under [the degree hypothesis (13)](the-first-binary-prefix-at-three-halves-of-the-final-rate.md#the-correction-in-the-original-count-at-the-degree-bound) we have $r/d\asymp H^{-4/3}L$ by (14) there. For $q=\lfloor H^{-\beta}\rfloor$ with fixed $2/3<\beta<1$, (1) gives

~~~math
               \ln J_q\le T_P-(\beta-2/3-o(1))dL.                      \tag{2}
~~~

At this scale $T_P\le (1+o(1))rH$, as shown below, and $\ln |S_{2r}|\sim3rH$. The bound $r\ln(3)/q$ from the smallest color is larger than $\ln |S_{2r}|$ by a factor tending to infinity. The saving in (2) is relative to the stated determinant. It need not be a fixed fraction of $rH$, and (1) does not prove the fixed-color inequality.

## Choosing one polynomial for every number of representations

By [the prefix estimates (5), (8) and (9)](the-first-binary-prefix-at-three-halves-of-the-final-rate.md#locating-the-first-crossing),

~~~math
    r=o(n),\qquad rH/d\gg H^{-1/3}L,\qquad
    E_P(w)\sim rH,\qquad E_P(3r)\sim rH ,
~~~

where $E_P(t)=f_P(t)-tH$. Take the threshold

~~~math
                     u=\tfrac12\ln(r/d)+L .
~~~

Then $du=o(rH)$, since $u=\tfrac12\ln(rH/d)+3L/2$. Use the modular relation lattice $\Lambda_j$ on $1,x,\ldots,x^{j-1}$. Minimize $`\ln\det M+u(j-\mathop{\mathrm{rank}}M)`$ over sublattices $M\subseteq\Lambda_j$, taking greatest rank at ties. Denote the minimum by $C_u(j)$.

For $2r\le j\le3r$ the fitting shifts of $P$ give

~~~math
         C_u(j)\le f_P(j-d)+du\le jH+(1+o(1))rH .                     \tag{3}
~~~

In particular the codimensions are $O(rH/L)$ and the lattices are nonzero. By [the consecutive-width argument](../2026-12-18/exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md#the-minimizing-spans) the codimensions decrease weakly, hence agree at consecutive widths $N,N+1$ in this interval. The cost is less than $\ln p$, so at $N$ the minimizing lattice consists of **all** fitting multiples of a primitive polynomial $G$ with nonzero end coefficients. Its degree $D$ is the codimension. Jensen gives $\ln M(G)\le C_u(N)/(N-D)=O(H)$, so after a possible sign change both end coefficients are units and $G$ is monic.

To see that $P$ divides $G$, first use the earlier threshold $\lambda=\sqrt H$ at width $2r$. The proof of [the prefix bound (6)](the-first-binary-prefix-at-three-halves-of-the-final-rate.md#recovering-the-excess-up-to-twice-the-final-rate) supplies an equal pair with lower width $i\sim2r$, $i+1\le2r$, and a fitting polynomial $G_0$ divisible by $P$. This part uses only the common lattice profile and consecutive widths, so does not require exclusion of pure substitutions. Indeed $C_\lambda(2r)\le(3+o(1))rH$ by the trial $P$, and all codimensions through $2r$ are at most $C_\lambda(2r)/\lambda=o(r)$. Jensen at $i$ gives $\ln M(G_0)\le(3/2+o(1))H$. Thus $G_0$ is a unit polynomial with no further nontorsion factor, since such a factor would contribute at least $h_n\sim H$.

Padding the minimizing lattice at $i$ into the one at $N$ gives $G\mid G_0$ by the variational inclusion at increasing thresholds. A cyclotomic factor of $G$ vanishing at $x$ would have order equal to the order of $x$, since the degree is below $p-1$. Then all fitting shifts of $G$ at width $N\le n$ would annihilate the list of distinct powers of this root of unity, contradicting the [root-of-unity determinant bound (2)](../2026-12-18/the-exact-lattice-cost-of-a-cycle-and-strict-increases-at-every-order.md#the-full-cycle) and (3). Hence $G$ contains $P$, as claimed.

In particular $d\le D$, $\ln M(G)=H$ and $f_G(N-D)\le C_u(N)=O(rH)$. For the original polynomial, $T_P\le E_P(r-d)\le(1+o(1))rH$ by monotonicity of the excess.

## Passing from modular agreements to integral ones

Let $\Pi$ project orthogonally off the fitting multiples of $G$ at $N$. The full-rank lattice $\Gamma=e^{-u}\Pi\Lambda_N$ in dimension $D$ is weakly stable, meaning that every sublattice has covolume at least one in its span. This is the [projected lattice inequality](../2026-12-18/exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md#the-minimizing-spans) for the chosen minimizer.

For each residue counted by $J_q$, choose $2q$ disjoint representative vectors $a_j$, padded by zeros to width $N$. Index the first half first. Choose an index $b$ with least squared norm and record $b$ and the vectors

~~~math
                  e^{-u}\Pi(a_j-a_b)\in\Gamma\qquad (1\le j\le2q).
~~~

The sum of their squared norms is at most $8r e^{-2u}=8dH^2$, since $`\sum_j\|a_j\|^2\le2r`$ and $`2q\|a_b\|^2\le2r`$. By [Letwin, Reis and Rothvoss, Corollary 4.4 (4.6)](https://arxiv.org/pdf/2610.29238#page=19), the Gaussian sum over $\Gamma$ with weight $`\exp(-\pi\|v\|^2/H)`$ is at most $(1-e^{-1/(2eH)})^{-D}$. The number of different records is at most

~~~math
              2q\exp(8\pi dH)(1-e^{-1/(2eH)})^{-2qD}
                                     =\exp(O(D)).
~~~

Here $d\le D$ and $\ln q\le L=O(d)$, for example from the [degree bound (2)](a-radial-saving-in-the-powered-discriminant-bound.md#choosing-the-weights).

Within each record subtract one fixed tuple of representatives from every tuple, obtaining differences $a'_j$. Their polynomial readings are now identical in $\mathbb Z[X]/(G)$ because $\Pi(a'_j-a'_b)=0$ and $G$ is monic. These common readings distinguish the residues by reduction modulo $p$. Multiply by $X^{-r}$, a unit of this order. In the power basis, denote the resulting integer vector by $z$. It has two real representations on the negative and positive intervals $[-r,0)$ and $[0,r)$ respectively. Indeed average the $q$ differences from each half. Each coordinate of either average has magnitude at most $2/q$, since within each tuple the supports were disjoint.

## Counting in the common ellipsoid

In the order let $v_j$ be the coordinate vector of $X^j$ and put

~~~math
       W_-=\sum_{-r\le j<0}v_jv_j^{\mathsf T},\qquad
       W_+=\sum_{0\le j\lt r}v_jv_j^{\mathsf T},\qquad
       A=W_-^{-1}+W_+^{-1}.
~~~

The matrices are positive definite since $D<r$. The least squared coefficient norm representing $z$ on either interval is $z^{\mathsf T}W_\pm^{-1}z$ by orthogonal projection. Thus $z^{\mathsf T}Az\le 8r/q^2$. By [complementary minors](a-logarithmic-number-of-extra-derivatives-from-scalar-observations.md#the-cost-of-the-finite-window-is-logarithmic-per-position) and unimodularity of the shift, the log determinant of a consecutive frame of length $l\ge D$, meaning the sum of the $v_jv_j^{\mathsf T}$, is $2f_G(l-D)$. The same proof works with repeated roots since the fitting shifts give an integral kernel basis. Consequently

~~~math
            -\tfrac12\ln\det A
                =\tfrac12\ln\frac{\det W_-\det W_+}{\det(W_-+W_+)}
                = T_G .
~~~

We need the cell estimate

~~~math
                          \ln\det(I+A)\ll DH .                       \tag{4}
~~~

Indeed the determinant for the sum of two positive semidefinite matrices plus the identity is bounded by the product of the two individual determinants with identity added. Factor out the first positive definite matrix with identity added and use contraction in the other determinant. For $W_-$ adding $I$ adds exactly the power basis at $0,\ldots,D-1$. For $W_+$ removing $I$ deletes the same basis. Thus

~~~math
 \begin{aligned}
  \ln\det(I+W_-^{-1})&=2(f_G(r)-f_G(r-D)),
  \\ \ln\det(I+W_+^{-1})&\le -\ln\det(I-W_+^{-1})
                  =2(f_G(r-D)-f_G(r-2D)).
 \end{aligned}
~~~

Both differences are $O(DH)$ since $f_G$ is nondecreasing and concave by shifting the preceding approximation in Gram–Schmidt, $f_G(r-D)\le C_u(N)=O(rH)$ and $D=o(r)$. This proves (4).

Put $a=r/(Dq^2)$ and add the unit cube centered at zero to each integer point under consideration. These translates have disjoint interiors. All lie in the ellipsoid with quadratic form $(a A^{-1}+I)^{-1}$ and squared radius $O(D)$. Indeed the original vectors have squared norm at most $8D$ in this metric and the added cube has squared radius at most $D/4$. The radius factor together with the Euclidean unit ball contributes at most $\exp(O(D))$ to volume. The remaining log volume is

~~~math
   \tfrac12\ln\det(a A^{-1}+I)
        = T_G+\tfrac D2\ln a+\tfrac12\ln\det(I+A/a).
~~~

The last determinant costs $O(D)$ by (4), since $\ln(1+x/a)\le\max(1,1/a)\ln(1+x)$ for $x\ge0$ and $H/a=HDq^2/r\ll1/L$. Summing over the records gives

~~~math
         \ln J_q\le T_G+\frac D2\ln\frac{r}{Dq^2}+O(D).             \tag{5}
~~~

## Returning to the original degree

Put $b(j)=f_G(j-D)-f_P(j-d)$ for $j\ge D$. Then $b$ is nondecreasing. Indeed in the $D$ by $j$ matrix of powers modulo $G$ replace the first $d$ rows by the power coordinates modulo $P$, leaving the last $D-d$ rows unchanged. This has determinant one as a change of row basis, since $P\mid G$ and the first $d$ columns reduce to the identity modulo $P$.

The determinant of the Schur complement of the first $d$ rows in the row Gram matrix is $e^{2b(j)}$. Its quadratic form at any fixed vector in $\mathbb R^{D-d}$ is the minimum squared norm of the corresponding linear combination of the last rows after adding any linear combination of the first rows. Adding a column cannot decrease this minimum, proving monotonicity. For $D=d$ the difference is identically zero.

Using the trial $P$ at width $N$ gives $b(N)\le-u(D-d)$. Consequently

~~~math
       T_G-T_P=2b(r)-b(2r)\le b(N)\le-u(D-d).
~~~

Also $D\ln(r/(Dq^2))\le d\ln(r/(dq^2))+(D-d)\ln(r/d)$. Since $u=\tfrac12\ln(r/d)+L$, substitution in (5) leaves an additional term $-L(D-d)+O(D)\le O(d)$. This proves (1).
