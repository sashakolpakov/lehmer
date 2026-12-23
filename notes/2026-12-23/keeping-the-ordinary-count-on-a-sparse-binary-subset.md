# Keeping the ordinary count on a sparse binary subset

## No increase of the alphabet

At length $n$ take any minimizing nontorsion algebraic unit $\alpha$ for the number of distinct binary readings. Equivalently one may take any [winning multiplier at the prescribed prime size](a-supporting-line-at-every-ordinary-minimum.md#a-single-polynomial-and-its-quotient-volume), of order at least $n^3$. Put

~~~math
     A_I=\sum_{j\in I}\{0,\alpha^j\},\qquad A=A_{[0,n)},\qquad
     S=\ln|A|,\qquad s=S/n,\qquad Z_0=2S-\ln|A+\alpha^n A|.
~~~

Intervals of positions contain only integers. In the finite version all readings use the winning multiplier modulo its prime.

**Theorem.** There is an absolute $\delta>0$ such that at all sufficiently small $s$ there exists $I\subseteq[0,n)$ with

~~~math
       \boxed{\displaystyle
         |I|\ll n s^{1/12},\qquad
           0\le S-\ln|A_I|\ll s^\delta X\ll s^\delta Z_0.}             \tag{1}
~~~

Here $X$ is the native excess defined below. All retained digits are still binary. In particular if $s$ tends to zero we can delete a fraction tending to one of the positions while preserving the two-block loss to relative error $O(s^\delta)$. There is no lower cutoff on the size of the loss. The [previous sparse construction](keeping-the-full-ordinary-count-on-an-alphabet-of-optimal-size.md) keeps the entire count with a larger alphabet.

We first select the sites backwards to control every remaining suffix. A small additional set of sites lets us recover the volume in the quotient by the relations at the full width.

## The data at two lengths

Use the algebraic unit. The prime version follows by the linked exact partition transfer through length $2n$. Write $\Lambda$ for the integer kernel of the reading in $n$ positions and $M$ for the greatest-rank minimizer over sublattices of $\Lambda$ of

~~~math
              \ln\det M+u(n-\mathrm{rank}\,M),\qquad u=\ln\sqrt2.
~~~

Determinants of lattices are Euclidean covolumes. Let $G$ be the primitive polynomial gcd of the rows of $M$, $H=\ln M(G)$ its log Mahler measure, $`k=n-\mathrm{rank}\,M`$ and $\ell=\ln(1/s)$. By the [ordinary rank estimate (4)](a-summable-doubling-bound-at-every-ordinary-minimum.md#from-an-ordinary-minimizer-to-a-polynomial), for an absolute $\rho>0$ we have

~~~math
          X=S-nH,\qquad 0\lt X\ll Z_0,\qquad k\ell\ll s^\rho X.
~~~

Take the [early lattice construction](a-growing-lattice-penalty-paid-by-every-ordinary-binary-count.md#the-early-lattice-and-the-error-scale) at parameter $B=s^{-1/12}$, called $A$ there. Put

~~~math
 \begin{aligned}
   &Y=\ln\det M+uk-nH,\qquad 1\ll Y\ll X\le S,\qquad
        \lambda=sB^4=B^{-8},
   \\ &m=\lceil Y/(sB)\rceil\ll n/B,\qquad
      \kappa=B^{-1/2},\qquad \sigma=B^2,\qquad \sigma_0=\sqrt B .
 \end{aligned}
~~~

We use a smaller $\sigma$ than in that construction. We have a monic unit polynomial $Q$ of degree $d\ll Y/\ell$ and a width $w\asymp Y/(sB^3)$, so $m\ge 2w$. Let $`T_i`$ be its lattice of fitting multiples at width $i$, $`F_i=\ln\det T_i`$ and $`P_i`$ orthogonal projection off the span of $`T_i`$ in $d$ orthonormal coordinates. Then $`T_n\subseteq M`$ by nesting and for $i\ge2w$ each column of $`P_i`$ has squared length at most $2\lambda$. Write $`P=P_n`$ and denote its columns by $`f_j`$. By [suffix comparison (7)](../2026-12-22/a-support-lower-bound-at-the-minimum.md#rounding-a-prescribed-center) the final $m$ columns are $`R P_m`$, with $`\|R\|\le1`$ and $`\ln|\det R|=F_m-F_n`$.

## A backward selection preserving the future Gram matrices

For $0\le j\le n-m$ write
$`Q_j'=\sum_{a\ge j}f_a f_a^{\mathsf T}`$, summing up to $n-1$. These matrices are positive definite since the last $m$ columns have rank $d$. For every $`j<n-m`$,

~~~math
              f_j^{\mathsf T}(Q_{j+1}')^{-1} f_j\le3\lambda .          \tag{2}
~~~

Indeed the left side is the least squared coefficient norm expressing $`f_j`$ by later columns. Project the first coordinate vector onto the span of $`T_w`$ and normalize the first coordinate to one. By the [endpoint estimate used in (8)](../2026-12-22/a-support-lower-bound-at-the-minimum.md#rounding-a-prescribed-center) the remaining squared norm is at most $e^{2\lambda}-1\le3\lambda$. Translate this column to begin at $j$ and apply $P$ to get the required relation.

Let $p=1/B$. Prescribe any set $L$ of sites to be included. Keep the last $m$ sites and then work backwards. Let $`R_j'`$ sum the same outer products as $`Q_j'`$ over retained sites only, and put $`D_j=R_j'-pQ_j'`$. Start with $`D_{n-m}=(1-p)RR^{\mathsf T}`$. Keep site $j$ if it belongs to $L$ or if

~~~math
                     f_j^{\mathsf T}D_{j+1}^{-1} f_j>1 .
~~~

This ensures $`D_j`$ stays positive definite. At a skipped site the log determinant decreases by at most $-\ln(1-p)\le 2p$ by the rank-one determinant identity. At each site kept by the strict test it increases by at least $\ln(2-p)$. A prescribed inclusion never decreases it. Since $`D_0\preceq I_d`$ and $`F_n-F_m\le\lambda n`$ by the shift increment bound at $w$ and subsequent concavity, the number of sites kept by the strict test is at most

~~~math
       \frac{2pn-d\ln(1-p)+2(F_n-F_m)}{\ln(2-p)}\ll pn.
~~~

The resulting set $I$ therefore has the properties

~~~math
 \begin{aligned}
       |I|&\le |L|+O(pn),\qquad C:=\sum_{a\in I} f_a f_a^{\mathsf T}
                       \succeq pI_d,
       \\ f_j^{\mathsf T}(R_{j+1}')^{-1}f_j&\le 3\lambda/p
                                    \qquad (j\in I,\ j\lt n-m).
 \end{aligned}                                                        \tag{3}
~~~

The last assertion follows from $`R_{j+1}'\succeq pQ_{j+1}'`$ and (2).

## Rounding on the retained sites

For every center $b$ supported on $I$ with $`\|b\|_\infty\le\kappa/4`$, there is a law of a vector $a$ with entries $\pm1$ on $I$ and zero elsewhere, such that $Z=Pa$ satisfies

~~~math
 \begin{aligned}
   \mathbb E\|Z-Pb\|^2
      &\le d\sigma^2(1+O(1/B)),
   \\ \mathsf H(Z)
      &\ge F_n-d\ln2+\tfrac d2\ln(2\pi e\sigma^2)-O(Y/B).
 \end{aligned}                                                        \tag{4}
~~~

We verify the changes to the [two-scale entropy estimate](a-growing-lattice-penalty-paid-by-every-ordinary-binary-count.md#entropy-before-the-final-quotient). For a vector $x\in\mathbb R^d$ define $D x$ by its entries $`f_j^{\mathsf T}C^{-1}x`$ on $I$, zero elsewhere. Thus $`PD=I_d`$. The rows have squared norms at most $2\lambda/p^2$ and their squared norms sum to $\mathrm{tr}(C^{-1})\le d/p$.

Take independent centered normal vectors $`X_1,W`$ of covariance $`\sigma^2 I_d,\sigma_0^2 I_d`$ respectively, each conditioned on its respective strips

~~~math
             \|D X_1\|_\infty\le\kappa/4,\qquad
             \|P_m^{\mathsf T}W\|_\infty\le\kappa/4 .
~~~

Both second moments can only decrease and each differential entropy loses $O(d/B)$. Indeed in the [strip argument (9)](../2026-12-22/a-support-lower-bound-at-the-minimum.md#two-scales-of-random-means), the negative log probability of the first event is at most $O((dp/\lambda)e^{-cB})$ since $\kappa^2 p^2/(\lambda\sigma^2)=B$. This follows by summing the Gaussian strip tails using the total squared row norm and the maximum squared row norm, then applying the Gaussian correlation inequality. For the second event use $2\lambda$ in place of $2\lambda/p^2$ and total squared norm $d$. Both negative logs are $O(d/B^2)$, so the same exponential moment argument with parameter $1/B$ applies.

Set $`b'=b+D X_1`$. On the retained prefix the coordinates are bounded by $1/32$ for sufficiently small $s$. For each such site the last estimate in (3) supplies a relation with coefficient one there and squared norm on later retained sites at most $3\lambda/p$. Take the resulting columns in increasing order and denote the prefix and suffix blocks by $`C_0`$ and $`B_0`$. The former is unit lower triangular. With $`P_0`$ denoting $P$ on the retained prefix, $`P_0 C_0=-R P_m B_0`$. Use the [matrix rounding theorem (2)](../2026-12-19/a-dimension-independent-determinant-condition-for-binary-self-affine-sets.md#the-matrix-rounding-theorem) on the matrix

~~~math
                    \begin{pmatrix} C_0&0\\ P_m B_0&I_d\end{pmatrix}.
~~~

Each column has squared norm below its diagonal at most $3\lambda/p\le67/3200$. Applied to the input consisting of the retained prefix $`b'_0`$ followed by $d$ zeros, the theorem gives prefix signs $`a_0`$ with

~~~math
             e=R^{-1}P_0(b'_0-a_0),\qquad \|e\|\le51\sqrt d .
~~~

Indeed the inverse error is bounded by $50$ in each coordinate, and the last $d$ output signs cost at most one more per coordinate. Choose the first admissible signs in a fixed order.

On the full suffix use independent signs conditional on $`X_1,W`$, of means $`b'_1+P_m^{\mathsf T}W`$, with $`b'_1`$ the suffix of $b'$. The means are bounded by $\kappa$. The [biased suffix estimate](a-growing-lattice-penalty-paid-by-every-ordinary-binary-count.md#entropy-before-the-final-quotient) applies with the original $m,w,\kappa,\lambda$ and gives

~~~math
      \mathsf H(Z\mid X_1,W)
           \ge F_m-d\ln2+\tfrac d2\ln(2\pi e)-O(Y/B).
~~~

The centered suffix fluctuation $\xi$ after projection by $`P_m`$ has conditional mean zero and second moment at most $d$. We have
$`R^{-1}(Z-Pb-X_1)=W+\xi-e`$. Hence

~~~math
 \begin{aligned}
    \mathsf I(W;Z\mid X_1)&\ge\mathsf h(W)-\tfrac d2\ln(2\pi e),
    \\ \mathsf I(X_1;Z)&\ge\mathsf h(X_1)-\ln|\det R|
                      -\tfrac d2\ln(2\pi e\sigma_0^2)-O(d/B).
 \end{aligned}
~~~

The first estimate subtracts the known $e$ in the estimation error. The second uses $`\mathbb E\|W+\xi-e\|^2\le d(\sigma_0^2+1+51^2)`$ since $e$ is independent of $W$. Adding gives the entropy assertion in (4), and the moment assertion follows by the triangle inequality in mean square since $`\sigma_0/\sigma=B^{-3/2}`$.

## Choosing extra sites to recover the volume

Let $E$ be orthogonal projection off the span of $M$ in $k$ orthonormal coordinates. Put

~~~math
       K=E[-1/2,1/2]^n,\quad J=E\Lambda,\quad
       V=\mathop{\mathrm{vol}}(K\bmod J),\qquad \beta=p\kappa/4.
~~~

Use volume induced by Euclidean volume on a fundamental domain. Choose $U$ uniformly on the image of $\beta K$ modulo $2J$. By the [quotient dilation inequality](one-volume-formula-for-all-images-of-an-ordinary-binary-word.md#a-single-projected-cube),

~~~math
          \mathsf h(U)=\ln\mathop{\mathrm{vol}}(\beta K\bmod 2J)
                           \ge\ln V+k\ln\beta .
~~~

Indeed the volume is $`2^k\mathop{\mathrm{vol}}((\beta/2)K\bmod J)`$. Choose a measurable lift $`b_*(U)\in[-\beta/2,\beta/2]^n`$ with $`E b_*(U)=U\bmod 2J`$. One can enumerate period shifts in the image and take a least norm point in the corresponding compact cube section, a piecewise affine choice by considering the faces.

Sample $L$ with independent inclusion probability $p$ on every site, independently of $U$, and let
$`b_j(U)=p^{-1}\mathbf 1_{j\in L}b_{*,j}(U)`$. Then $`\|b(U)\|_\infty\le\kappa/8`$. Independence between positions gives

~~~math
     \mathbb E_{L,U}\|P(b(U)-b_*(U))\|^2
        \le\frac{\beta^2}{4p}\sum_j\|f_j\|^2
        =\frac{\beta^2 d}{4p}.
~~~

Fix one $L$ with $`|L|\le4pn`$ and the last estimate over $U$ at most four times the displayed bound. Such a choice exists by Markov's inequality on both quantities. Use (3) with this prescribed set. We obtain $`|I|\ll pn`$. For each $U$ use the distribution in (4) at $b(U)$. The triangle inequality in mean square gives

~~~math
 \begin{aligned}
   \mathbb E\|Z-P b_*(U)\|^2
       &\le d\sigma^2(1+O(1/B)),
   \\ \mathsf H(Z\mid U)
       &\ge F_n-d\ln2+\tfrac d2\ln(2\pi e\sigma^2)-O(Y/B).
 \end{aligned}                                                        \tag{5}
~~~

This comparison with the original lift, before setting coordinates to zero, permits integration over the entire center domain with the same set $I$ for all centers.

## Recovering the count in the original reading

Write $`D_0`$ for the reading at $\alpha$ of the bits $`(a_j+1)/2`$ on $I$, putting zero elsewhere. It is determined by $Z$ since $P$ has integer kernel $`T_n`$ by monic division, and $`T_n\subseteq\Lambda`$. For each fixed $`D_0`$, all possible $Z$ lie in one coset of $2P\Lambda$. We apply the [integrated posterior estimate](a-projected-center-at-the-logarithmic-penalty.md#integrating-the-posterior-over-the-center) to (5), recording the argument for the sparse support.

Let $\Gamma=PM$ and $`L_0=EP^{\mathsf T}`$. By nesting, $`L_0`$ has orthonormal rows with $`E=L_0P`$, and the kernel of $`L_0`$ on $P\Lambda$ is $\Gamma$ by saturation of $M$ in $\Lambda$. In particular $`\mathop{\mathrm{rank}}\Gamma=d-k`$ and $`\ln\det\Gamma=\ln\det M-F_n`$. For any coset $\mathcal D$ of $2P\Lambda$,

~~~math
  \int_{\beta K\bmod 2J}\sum_{z\in\mathcal D}
       \exp\left(-\frac{\|z-P b_*(u)\|^2}{2\sigma^2}\right)\,du
   \le
     \frac{(\sqrt{2\pi}\sigma)^d}{2^{d-k}\det\Gamma}
                                  \exp(O(d e^{-c\sigma^2})).             \tag{6}
~~~

To see this, sum in each fiber of $`L_0`$ by the centered Gaussian bound on $2\Gamma$. Poisson summation gives the factor $(\sqrt{2\pi}\sigma)^{d-k}/(2^{d-k}\det\Gamma)$ times a dual theta sum. By optimality at price $\ln\sqrt2$, $`\sqrt2\,\Gamma^\vee`$ has every sublattice determinant at least one. The [weakly stable Gaussian bound (2)](../2026-12-18/the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md#a-gaussian-bound-relative-to-the-integer-lattice) thus bounds the extra factor by $\exp(O(d e^{-c\sigma^2}))$. In the remaining $k$ directions $`L_0 P b_*(u)=u\bmod 2J`$. Summing over the coset of $2J$ unfolds the integral to at most the full Gaussian integral.

The entropy of $(U,Z)$ relative to quotient volume and counting measure, given $`D_0`$, is at most the log of the bound in (6) plus $d/2+O(d/B)$ by relative entropy and the moment in (5). Subtract this from $\mathsf h(U)+\mathsf H(Z\mid U)$ to obtain

~~~math
 \begin{aligned}
     \ln|A_I|
        &\ge\mathsf H(D_0)
         \ge \ln\det M+\mathsf h(U)-k\ln2-O(Y/B)
        \\ &\ge \ln\det M+\ln V-O(k\ell+Y/B).
 \end{aligned}
~~~

Finally $S\le\ln\det M+\ln V+k\ln2$. Indeed $E\mathbb Z^n$ has covolume $1/\det M$ by saturation, and a fundamental cell can be chosen inside $K$ by rounding coordinates before projection. Translations of this cell by distinct centered binary readings are disjoint modulo $J$ up to null sets and fit inside $2K\bmod J$. Use the quotient dilation inequality. Now $k\ell\ll s^\rho X$ and $Y/B\ll s^{1/12}X$ prove (1).

## Consequences for the loss

With the same $I$ write $`Z_I=2\ln|A_I|-\ln|A_I+\alpha^n A_I|`$. Then

~~~math
                        Z_I=Z_0+O(s^\delta Z_0).                      \tag{7}
~~~

The lower bound follows from (1) by inclusion for the two-block outputs. For the upper bound, the log of the largest fiber of $(a,b)\mapsto a+\alpha^n b$ on $A^2$ is at most $`Z_0+2(\ln|A+A|-S)`$. Indeed add an arbitrary member of this fiber to one representative of each output. The resulting pair in $(A+A)^2$ recovers the output up to a known translation and hence recovers both input pairs. This bounds the largest fiber on $`A_I^2`$ as well. The [alphabet comparison (2)](one-volume-formula-for-all-images-of-an-ordinary-binary-word.md#a-single-projected-cube) gives $`\ln|A+A|-S\le k\ln2+O(s^{1/48}X)`$. Decreasing $\delta$ proves (7). In the prime version the partition identification through $2n$ transfers (1) and (7) directly.

In particular at $n=2^j$ put $`s_j=s`$ for the minimum and use (7) separately at each length. Since $`Z_0\le2n(s_j-s_{j+1})`$ by minimality at twice the length, for every $`0<\eta<\delta`$ the errors obey

~~~math
    \sum_{j\ge j_0} s_j^{-\eta}\frac{|Z_I-Z_0|}{2^j s_j}
         \ll \sum_{j\ge j_0} s_j^{\delta-\eta-1}(s_j-s_{j+1})
         \ll s_{j_0}^{\delta-\eta}
~~~

when $`s_{j_0}`$ is sufficiently small, by integration along the decreasing rates. One may choose $I$ just by maximizing the binary count among subsets of size at most $C n s^{1/12}$ for a sufficiently large absolute $C$, since the proof of (7) uses only the deficit in (1). This replaces the full two-block loss by a sparse binary experiment with summable error. It still leaves the required bound on the sum of the normalized losses open.

## A weighted choice closer to the square root

For each fixed $`0<\epsilon<1/2`$, the same conclusions hold with

~~~math
             |I|\ll_\epsilon n s^{1/2-\epsilon},\qquad
             S-\ln|A_I|\ll_\epsilon s^{\delta_\epsilon} X             \tag{8}
~~~

for some $`\delta_\epsilon>0`$. We change both the scale at which the recurrence is selected and the determinant test for skipping a site. It suffices to take $\epsilon\le1/4$, since larger values follow from $1/4$. All thresholds below may depend on $\epsilon$. Put

~~~math
  B=s^{-\epsilon/4},\qquad \lambda=\sqrt s,\qquad
  p=256\lambda,\qquad l=\lceil B Y/\lambda\rceil,\qquad
  m=\lceil B^3 Y/\lambda\rceil .
~~~

Keep $\kappa=B^{-1/2}$, $\sigma=B^2$, $`\sigma_0=\sqrt B`$. In particular $\lambda\le B^{-4}$, $m\ll n B^3\sqrt s=o(n)$, and $m/l\asymp B^2$.

### Changing the width of the recurrence

At widths $i$ from $l$ to $2l$ the ordinary cost at $\lambda$ is at most $Y+iH=O(Y)$, since the ordinary cost at $u$ minus $iH$ is [nondecreasing up to the original width](a-growing-lattice-penalty-paid-by-every-ordinary-binary-count.md#the-early-lattice-and-the-error-scale). Here $H\le s$ and $l s=O(Y)$. The codimensions are at most $O(Y/\lambda)=O(l/B)$, so we can take a consecutive equality at $w,w+1$ in this range. The same argument there gives a monic unit polynomial $Q$, the lattices $`T_i`$, the projection and endpoint bounds of (2), and $`F_{w+1}-F_w\le\lambda`$. For the degree estimate, $`F_w\ll Y`$ and $`F_{2w}\le2F_w+d\lambda\ll Y`$ by splitting the list of shifts and bounding the extra $d$ increments by $\lambda$. The projected lattice at $2w$ has determinant $`e^{-F_{2w}}`$ and is spanned by vectors of length at most $\sqrt{2\lambda}$. Hadamard gives $d\ll Y/\ell$.

The [biased suffix estimate](a-growing-lattice-penalty-paid-by-every-ordinary-binary-count.md#entropy-before-the-final-quotient) still gives the same error $O(Y/B)$. Indeed at $q=\lfloor B\rfloor$ the two relative errors $2qw/m$ and $\kappa^2$ are $O(1/B)$, the expected displacement cost is $O(\lambda d)$ and $`w e^{-c q}+m e^{-c/\lambda}=O_\epsilon(Y/B)`$. The required quotient and one-step bounds at $w$ are exactly the ones from the optimizer at $\lambda$.

### A different weight at each site

Define $`p_j=p+B^3\|f_j\|`$. Then

~~~math
         p\le p_j\le 1/2,\qquad
         \sum_j p_j\le np+B^3\sqrt{nd}\ll B^3 n\sqrt s
~~~

for small $s$. The upper bound on each uses $`\|f_j\|\le\sqrt{2\lambda}`$ and $\lambda B^6=s^{1/2-3\epsilon/2}$.

Keep all suffix sites and any prescribed set $L$ as before. For the backwards sweep use

~~~math
       C_j=\sum_{a\ge j,\ a\in I} f_a f_a^{\mathsf T}/p_a,\qquad
       D_j=C_j-Q'_j .
~~~

The initial $`D_{n-m}`$ dominates $RR^{\mathsf T}$. At a prefix site retain $j$ if prescribed or if $`f_j^{\mathsf T}D_{j+1}^{-1}f_j>p_j`$. A skip subtracts $`f_j f_j^{\mathsf T}`$ from $`D_{j+1}`$ and decreases the log determinant by at most $`2p_j`$. A retention adds $`(1/p_j-1) f_j f_j^{\mathsf T}`$, increasing the log determinant by at least $`\ln(2-p_j)`$ if the test fired. Since $`D_0\preceq p^{-1}I_d`$, the number of strict tests firing is at most a constant times

~~~math
      \sum_j p_j + d\ln(1/p)+2(F_n-F_m)
                      \ll B^3 n\sqrt{s},
~~~

using $d\ell\ll Y$ and $`F_n-F_m\le n\lambda`$. On all suffixes of the list starting in the prefix, the unweighted retained Gram matrix dominates $`p C_j\succeq pQ'_j`$. This proves the last assertion of (3), with $`3\lambda/p=3/256<67/3200`$ as needed for triangular rounding.

### The inverse used in the strips

Use $`C_0`$ here for the full **weighted** retained Gram matrix. The right inverse for the first Gaussian now has rows $`p_j^{-1}f_j^{\mathsf T} C_0^{-1}`$ at retained positions and zero elsewhere. In fact $`C_0\succeq I_d`$ and

~~~math
   \max_{j\in I}p_j^{-1}\|C_0^{-1}f_j\|\le B^{-3},\qquad
   \sum_{j\in I}p_j^{-2}\|C_0^{-1}f_j\|^2
                         \le p^{-1}\mathrm{tr}(C_0^{-1})\le d/p .
~~~

Thus the strip exponent for the first Gaussian is at least a constant times $\kappa^2 B^6/\sigma^2=B$. The negative log probability is $`O((d/p)B^6 e^{-cB})=O_\epsilon(d/B^2)`$. The second Gaussian uses $`\kappa^2/(\lambda\sigma_0^2)=1/(\lambda B^2)\ge B^2`$. These bounds and the suffix and triangular estimates above give (4) with the new parameters.

Choose the extra random sites with the same probability $p$ at every site as before, so $`|L|\le4pn`$ and $\beta=p\kappa/4$. In (5) the extra mean square error is $O(dp\kappa^2)$ and in the volume step $`|\ln\beta|=O(\ell)`$. Thus the proof through (6) gives loss $O(k\ell+Y/B)$, and the retained size is $O(n B^3\sqrt s)$. This proves (8) with $`\delta_\epsilon=\min(\rho,\epsilon/4)`$ when $\epsilon\le1/4$. The proof of (7) and the summability assertion apply with a smaller exponent if necessary.
