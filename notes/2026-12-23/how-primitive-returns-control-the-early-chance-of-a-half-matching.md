# How primitive returns control the early chance of a half matching

## A bound uniform in the reserved position

Take the positions $[0,N)$ with weights $x^j$. Reserve any position $i$ and sample each other position independently with probability $q$ to form $`J_q`$. Write $`\nu_J`$ for the law of the sum of a uniform subset of $J$, given $J$. Put

~~~math
  m_i(J)=\sum_y\min\{\nu_J(y),\nu_J(y-x^i)\},
  \qquad M_i(q)=\mathbb E m_i(J_q).
~~~

The [half matching](one-random-order-and-a-half-matching-of-ordinary-subsets.md#a-single-prescribed-sample-size) succeeds when $`m_i(J)\ge1/2`$. Work in either of two settings.

* Take a nontorsion algebraic unit $x$ of degree $d$ with $H=\ln M(x)\le1/10$. Use any $N\ge1$.
* Take an odd prime $p$, $`N=\lceil\log_2p\rceil`$, and $x$ of order at least $N$ modulo $p$. Write $`s=N^{-1}\ln|A_N|`$ for the log count per site of distinct ordinary subset sums. Suppose $s$ is below a sufficiently small absolute constant. We specify a common lift $\beta$ of $x$ below, and use $d=\deg\beta$ and $H=\ln M(\beta)$.

On the doubled list $[0,2N)$ let $`P_l`$ count primitive signed returns of cost $l$ at $x$. A signed return is a nonzero vector with entries in $`\{0,1,-1\}`$ whose weighted sum vanishes. Its cost is its number of occupied sites. Primitivity means no nonempty proper selection of its signed terms sums to zero. Count both signs.

**Theorem.** Put $h=H+d/N$. For an integer $K\ge2$ with $K\le \exp(c\ln(1/s)/s)$ in the prime setting, and $`0<q\le\min(1/8,c h/K^2)`$, we have

~~~math
 \boxed{\displaystyle
    \max_{0\le i\lt N} M_i(q)
       \ll \frac1N\sum_{2\le l\lt K} P_l q^{l-1}
                           +\left(\frac{C K^2 q}{h}\right)^{K-1}.}       \tag{1}
~~~

All constants are absolute. The same bound up to an absolute factor holds for the probability of success. Both conclusions apply to a uniform sample of size $b\ge1$ with $q=2b/(N-1)$ in the indicated range.

Thus absence of signed returns below cost $K$ gives a power $K-1$ at every position, including the endpoints. If $NH\ge Kd\ln K$, absence on the **original** list suffices. Indeed a primitive return below cost $K$ in the lift has diameter at most $(K-1)d\ln K/H$ by the [norm bound across each gap](../2026-12-22/a-single-power-removes-all-short-signed-relations.md#gaps-in-a-minimal-relation). The proof of that bound at power one works for every unit. Such a return can be translated inside the original list and then reduced at the prime. Below we verify that the short returns agree in the two settings.

For example, if the first possible cost is at least a small constant times $\sqrt{h/q}$, taking $K$ of this order gives $`M_i(q)\ll\exp(-c'\sqrt{h/q})`$ for $q/h$ sufficiently small, subject to the prime restriction on $K$. The estimate still uses a sampling density proportional to $h$ or smaller. The open test asks for a fixed positive density even as $h$ tends to zero.

## From one reserved bit to all signed returns

This step works over either field without the smallness assumptions. For $W=[0,2N)$ write

~~~math
        Z_W(z)=\sum_{\substack{v\in\{0,\pm1\}^W
                            \\ \sum_{j\in W} v_jx^j=0}}
                           z^{|\mathop{\mathrm{supp}}v|}.
~~~

Include the zero vector. On an independent mask $`R_u`$ of density $u$ in $W$ let

~~~math
      D(u)=\mathbb E\big[|R_u|\ln2-\mathsf H(\nu_{R_u})\big].
~~~

The entropy is in nats. For a fixed mask $R$, the entropy loss is at most

~~~math
       \ln\left(2^{|R|}\sum_y \nu_R(y)^2\right)
                        = \ln Z_R(1/2).
~~~

The inequality follows by Jensen. The identity counts pairs of words by their difference, with two choices at each site where the difference is zero. A second application of Jensen gives $`D(u)\le\ln Z_W(u/2)`$.

Differentiate the multilinear expectation defining $D$. The contribution of site $j$ is the expected conditional entropy of the fair bit $`B_j`$ given the sum on $`R\cup\{j\}`$, where $R$ is drawn at density $u$ off $j$. Indeed it is the input entropy $\ln2$ less the increase in sum entropy on adding $j$. Twice the smaller posterior probability of $`B_j`$, averaged over the sum for this mask, is $`m_j(R)`$ by Bayes' rule. The chord bound for binary entropy therefore gives a contribution at least $`(\ln2)\mathbb E m_j(R)`$.

Fix $i$. For each of the $N$ choices $j=i,\ldots,i+N-1$ keep only the sites in $[j-i,j-i+N)$. Removing sites can only decrease overlap by the contraction of total variation under convolution. Multiplication by the invertible scalar $x^{j-i}$ identifies the restricted experiment with the original one at $i$. For $q\le u\le2q\le1$ we obtain $`D'(u)\ge N(\ln2)M_i(q)`$ by monotonicity. Consequently

~~~math
        N q(\ln2)\max_i M_i(q)\le D(2q)\le\ln Z_W(q).                \tag{2}
~~~

Success probability is at most twice mean overlap. For the uniform sample statement, $`|J_q|`$ has mean $2b$ and second moment at most $4b^2+2b$. Cauchy–Schwarz on $`|J_q|\ge b`$ gives probability at least $1/6$ for this event. Couple all sizes by prefixes of one random order and use monotonicity again.

## A finite-width change to the contour bound

First work at a unit $\beta$, taking $\beta=x$ in the algebraic setting. If $d\ge 2N$ all powers on $W$ are independent over the rationals. Otherwise we claim that the [two-sided contour bound (1)](../2026-12-22/a-two-sided-contour-bound-for-integer-relations.md) for this list holds with $H$ replaced by $h$. In particular, for integer returns with no nonempty signed subrelation of cost below $K$, allowing multiplicities as there, their series $`W_K`$ satisfies

~~~math
                         \ln W_K(q)
              \ll Nq(CK^2q/h)^{K-1}.                                \tag{3}
~~~

Here are the changes to the contour proof. By reversing the list and using $\beta^{-1}$ if necessary we can take the real embedding vector $U$ on the conjugates of modulus at most one, of real dimension $`d_0\ge d/2`$. Use the matrix

~~~math
         A=e^{-\lambda}T,\qquad \lambda=1/(40N),
         \qquad \widetilde H=-\ln|\det A|=H+\lambda d_0 ,
~~~

where $T$ represents multiplication by $\beta$ on this space. We have $h/80\le\widetilde H\le 3/20$. The matrix $A$ is a strict spectral contraction, and every nonzero field element still gives a cyclic vector by distinctness of the scaled eigenvalues. The [scalar product construction](../2026-12-22/a-two-sided-contour-bound-for-integer-relations.md#a-common-scalar-product) uses just these properties and the absolute determinant of $A$. Keep the shape vectors $U(f(\beta))$ and all original field labels. Use $A$ in the normalization, the time ordering and all pair correlations. The frame bounds and the counts of shapes and conflicts follow with $\widetilde H$ throughout, since those counts use only the relative placement of the children and the two signs to specify the parent.

The [shift functional](../2026-12-22/a-two-sided-contour-bound-for-integer-relations.md#conflicts-and-the-shift) for the earliest placement $(f,i)$ now takes the form

~~~math
      D_f(\xi)=e^{-\lambda i}
        \frac{\langle w,A^{-(i-h_f)}U(\xi)\rangle}{\|w\|^2},
                    \qquad w=A^{h_f}U(f(\beta)).
~~~

Since $U(\beta^j g(\beta))=e^{\lambda j}A^j U(g(\beta))$, this functional is one at its own label and its cross terms acquire just the factor $e^{\lambda(j-i)}\le e^{1/20}$. In particular the bound at a weak neighbor is at most $`e^{1/20+2\widetilde H}/(100K)<1/(2K)`$ and the square sum grows by at most $e^{1/10}$. The shift identity holds by additivity on the actual field labels. These are all the changes needed to the contour estimate and its extraction of large groups, proving (3).

Peel primitive subrelations of cost below $K$ off a signed return one at a time until none remain. They have disjoint supports, and the remainder is counted by $`W_K`$. The chosen primitive vectors and the remainder determine the original vector by addition. Allowing all choices of primitive vectors independently gives

~~~math
       Z_W^\beta(q)\le W_K(q)
                 \prod_{2\le l\lt K}(1+q^l)^{P_l^\beta},               \tag{4}
~~~

where the superscript indicates equality at $\beta$. Equations (2) through (4) prove (1) for units.

## Short returns in the prime cycle

Use the [doubled-width common lift](../2026-12-21/overlap-at-every-prescribed-translation-below-the-mask-threshold.md#why-the-prime-cutoff-works-up-to-twice-the-bit-length) with the full list as the initial sparse mask. We recall the parameters to make the range of $K$ precise. Let $`C_v(m)`$ minimize

~~~math
             \ln\det L+v(m-\mathop{\mathrm{rank}}L)
~~~

over sublattices $L$ of the integer kernel on $[0,m)$ at $x$ modulo $p$, using covolume in the span. Take the largest minimizing lattice. With $a=\ln\sqrt2$, put $`b_0=C_a(N)/N\le48s`$ and $`t=\ln(1/b_0)/(16b_0)`$. The slope estimate there gives codimension at most $`4Nb_0/\ln(1/b_0)`$ at width $2N$ and parameter $a$. Thus $`C_t(2N)\le 2Nb_0+N/4`$ and $`C_t(4N)<\ln p`$ by subadditivity for sufficiently small $s$. The common factor argument supplies a nontorsion unit $\beta$ reducing to $x$, of degree at most $`4Nb_0/\ln(1/b_0)`$ and log measure $H\ll s$. Every row of the minimizing lattice $L$ at width $2N$ and parameter $t$ vanishes at $\beta$.

Every signed return of cost less than $e^{2t}$ lies in the real span of $L$. Otherwise adjoining it increases the rank by one while multiplying the covolume by at most its norm, strictly less than $e^t$. This contradicts minimality. Thus the return vanishes at $\beta$, and conversely equality there implies equality at $x$ by reduction. This applies to each subrelation as well. In particular $`P_l^\beta=P_l`$ for $`l<K`$.

For the remaining terms apply the [signed series projection inequality (3)](../2026-12-19/sparse-signed-counts-and-distinct-binary-sums-on-every-mask.md#transferring-the-signed-series) at this lattice. Its proof only needs the minimizing property and vanishing of the rows at the lift. With $v=2q/(1+2q)\le1/4$ and $\Lambda=e^{2t}/(32\pi\mathrm e)$ it gives

~~~math
            0\le\ln Z_W(q)-\ln Z_W^\beta(q)
                     \le -4N\ln(1-v^\Lambda)\ll N(2q)^\Lambda .
~~~

Since $t\gg\ln(1/s)/s$, the restriction on $K$ ensures $\Lambda\ge K$ by taking the absolute constant small. This error is absorbed by (3) after enlarging $C$. Substitution in (2) and (4) proves (1).
