# A growing lattice penalty paid by every ordinary binary count

A binary count controls a lattice minimum even when the price of each missing dimension grows almost as half the logarithm of the inverse rate. The error is a small fraction of the **excess**, which can be much smaller than the count in logarithms. The coefficient one half is sharp in this generality.

## A bound for one recurrence

Let $P$ be any nonconstant monic integer polynomial with constant term $\pm1$, allowing repeated roots. Let $S$ be the natural logarithm of the number of binary remainders of length $n$ modulo $P$. For the integer lattice $`\Lambda_j`$ of multiples of $P$ fitting in $j$ coefficient places, put

~~~math
 B_v(j)=\min_{M\subseteq\Lambda_j}\{\ln\det M+v(j-\mathop{\mathrm{rank}} M)\}.
~~~

Take Euclidean covolumes in the spans, including $\det 0=1$. Take the greatest rank at ties. Use $u=\ln\sqrt2$ and let $G$ be the primitive gcd with positive leading coefficient of the rows of the minimizer at $`B_u(n)`$. Write

~~~math
   s=S/n,\qquad \ell=\ln(1/s),\qquad
   H=\ln M(G),\qquad X=S-nH .
~~~

Here $M(G)$ denotes Mahler measure.

**Theorem.** For sufficiently small $s$, the gcd exists, is monic with unit constant term, and $X>0$. Uniformly for $\ell^2\le A\le s^{-1/12}$,

~~~math
 \boxed{\displaystyle
      B_{\ell/2-5\ln A}(n)\le S+O(X/A).}                              \tag{1}
~~~

In particular $`B_{\ell/4}(n)\le S+O(s^{1/20}X)`$, and $`B_{\ell/2-10\ln\ell}(n)\le S+O(X/\ell^2)`$. For $P=T-1$, $S=\ln(n+1)$ and $`B_v(n)=v+\tfrac12\ln n`$ for $v\ge u$. Indeed the $n-1$ consecutive differences have length $\sqrt2$ and generate the full kernel, so adjoining them to any trial cannot increase its cost. Thus no coefficient strictly larger than $1/2$ works with error $o(S)$ in this generality.

A [further projection argument](a-projected-center-at-the-logarithmic-penalty.md#the-estimate) gives the larger penalty $\ell/2-\ln\ell-O(1)$ with a power saving in the error and pays an additional $\ln\ell$ for each direction of the actual remainder space.

## The early lattice and the error scale

We use the [two Gaussian scales in the support bound at a minimum](../2026-12-22/a-support-lower-bound-at-the-minimum.md#two-scales-of-random-means). There the final estimate had an error involving the codimension. We change the final threshold so that the entropy contributed by each unused direction pays for it. We give the parameter checks including the earlier part of the argument, as there is no minimizing hypothesis on $P$.

By the [binary comparison (1)](../2026-12-18/the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md), $`B_u(n)\le48S`$. Thus the minimizing lattice is nonzero. Its codimension $`k_0`$ is positive because $`\Lambda_n`$ is a kernel with nontrivial free quotient. Orthogonalize an integer echelon basis in order of increasing degree. Each residual is divisible over the reals by $G$ and its leading coefficient has magnitude at least the leading coefficient of $G$, by Gauss's lemma before orthogonalization. Jensen and Parseval give length at least $e^H$. Hence $H=O(s)$. The constant coordinate is active. Otherwise divide every row by $T$ and pad at the other end. This preserves membership in the kernel since $P(0)=\pm1$, and gives another greatest-rank minimizer with a smaller minimum order of vanishing at zero, contradicting uniqueness by nesting. Thus $G(0)\ne0$ and both endpoints of $G$ are units. Set

~~~math
     Y=B_u(n)-nH,\qquad (u-H)k_0\le Y\le48S .
~~~

At every $i\le n$, $`B_u(i)-iH`$ is nondecreasing in $i$. Indeed the [nesting and saturation properties](../2026-12-18/exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md#the-minimizing-spans) put the rows of the shorter minimizers in the multiples of $G$. Intersect a minimizer with the last-coordinate hyperplane. If that coordinate is active, the rank-one orthogonal quotient has length at least $e^H$ by the same leading coefficient argument. Otherwise the dimension penalty decreases by $u$ upon shortening. It follows that

~~~math
               B_\lambda(i)\le iH+Y\qquad(0<\lambda\le u).
~~~

Choose

~~~math
 \lambda=s A^4,\quad L=\lceil Y/(sA^3)\rceil,\quad
 m=\lceil Y/(sA)\rceil,\quad q=\lfloor A\rfloor,\quad
 \kappa=A^{-1/2},\quad \sigma_0=\sqrt A,\quad \sigma=s^{-1/2}A^{-3}.
~~~

Thus $\sigma\ge A^3$, $m=o(n)$, $L=o(m)$ and $\lambda\le A^{-8}$. At widths $L\le i\le 2L$ use the entire kernel at threshold $\lambda$. The codimension is $O(Y/\lambda)=O(L/A)$ since $`B_\lambda(i)=O(Y)`$. The codimensions are nonincreasing by inclusion under both shifts. At some $`L\le w<2L`$ the codimensions at $w,w+1$ are equal to the same $d$. By the consecutive-width argument in the nesting reference the minimizers are the fitting shifts of a primitive polynomial $Q$ with nonzero endpoints, of degree $d$. Saturation holds since the remainder quotient is torsion free. Jensen gives $\ln M(Q)\ll Y/(w-d)\ll sA^3$, hence $Q$ is monic with unit constant term after normalization.

Write $`T_i`$ for the fitting shift lattice of $Q$, $`F_i=\ln\det T_i`$ and $`P_i`$ for orthogonal projection off its span in orthonormal coordinates. For $i\ge2w$, each coordinate lies at the endpoint of a translated $w$-block. The active coordinate quotient of $`T_w`$ has length at most $e^\lambda$, so $`\|P_i e_a\|^2\le 2\lambda`$ for each coordinate vector. Also $`F_{w+1}-F_w\le\lambda`$ by padding. At $2w$, $`F_{2w}=O(Y)`$ by subadditivity of log shift volumes and $`F_{w+1}-F_w\le\lambda`$. Here the extra $d$ shifts cost at most $d\lambda=O(Y)$ in total. The projected coordinate lattice has determinant $`e^{-F_{2w}}`$ by saturation. Hadamard on $d$ independent projected coordinates gives $`d\ln(1/(2\lambda))\le2F_{2w}`$, in particular $d\ll Y/\ell$.

## Entropy before the final quotient

For clarity we record exactly what is needed from the [biased suffix estimate (6)](../2026-12-22/a-support-lower-bound-at-the-minimum.md#the-entropy-of-biased-signs-on-the-suffix) through [the entropy estimate (12)](../2026-12-22/a-support-lower-bound-at-the-minimum.md#entropy-before-reduction-to-the-reading). For some distribution on signs $`a\in\{-1,1\}^n`$, with $`Z=P_n a`$,

~~~math
 \begin{aligned}
  \mathbb E\|Z\|^2&\le d\sigma^2(1+O(1/A)),
  \\ \mathsf H(Z)&\ge F_n-d\ln2+\tfrac d2\ln(2\pi e\sigma^2)-O(Y/A).
 \end{aligned}                                                       \tag{2}
~~~

Here and below entropy uses nats. These estimates apply with center zero and with the parameters above for the following reasons.

* In the [weighted Gaussian integral](../2026-12-22/a-support-lower-bound-at-the-minimum.md#the-weighted-gaussian-integral), the block cost uses only the orthogonal quotient bound $e^\lambda$ per rank on $`T_w`$, and the extension uses $`F_{w+1}-F_w\le\lambda`$. We have $\beta=2qw/m=O(1/A)$ and $\kappa^2=1/A$. The determinant error on a suffix displacement $z$ is $`O(d/A+\lambda\|z\|^2)`$. Its expectation is $O(d/A)$ since $`\mathbb E\|z\|^2\le d`$. The two tail errors $we^{-cq}+me^{-c/\lambda}$ are $O(Y/A)$ since $A\ge\ell^2$. Thus independent suffix signs with means of absolute value at most $\kappa$ have projected entropy at least $`F_m-d\ln2+(d/2)\ln(2\pi e)-O(Y/A)`$.
* The [prefix rounding (7)–(8)](../2026-12-22/a-support-lower-bound-at-the-minimum.md#rounding-a-prescribed-center) uses $m\ge2w$, the endpoint projection bound and $3\lambda\le67/3200$. It gives the suffix matrix $R$ with $`\|R\|\le1`$, $`\ln|\det R|=F_m-F_n`$ and the inverse error at most $51\sqrt d$.
* For $i=n,m$ use the two independent centered Gaussians $`X_1,W`$ of scales $`\sigma,\sigma_0`$, each conditioned on $`\|P_i^{\mathsf T}x\|_\infty\le\kappa/4`$. In the [strip estimate (9)](../2026-12-22/a-support-lower-bound-at-the-minimum.md#two-scales-of-random-means) the negative log probability is $O((d/\lambda)e^{-cA})=O(d/A^2)$ since $\kappa^2/(\sigma^2\lambda)=A$. Use the exponential moment there with parameter $1/A$. Each differential entropy loses $O(d/A)$ and the second moment can only decrease.

Round the prefix of $`P_n^{\mathsf T}X_1`$ and add $`P_m^{\mathsf T}W`$ to the means on the suffix as in that construction. The conditional entropy given both Gaussians has the suffix lower bound. The conditional information about $W$ given $`X_1`$ is at least $\mathsf h(W)-(d/2)\ln(2\pi e)$ since the estimation error has second moment at most $d$. Also $`\mathbb E\|R^{-1}(Z-X_1)\|^2\le d(\sigma_0^2+51^2+1)`$ by the rounding estimate. Hence the information about $`X_1`$ is at least

~~~math
       \mathsf h(X_1)-\ln|\det R|-\tfrac d2\ln(2\pi e\sigma_0^2)-O(d/A).
~~~

Adding proves the entropy bound in (2). The second moment bound follows by the triangle inequality in mean square since $`\sigma_0/\sigma\le A^{-5/2}`$.

## Raising the last threshold

Put $v=\ell/2-4\ln A$, so $\sigma e^{-v}=A$. Use a greatest-rank minimizer $M$ for $`B_v(n)`$ and write $`k=n-\mathop{\mathrm{rank}}M`$. All shifts of $`T_w`$ into width $n$ lie in $M$ by nesting, so $`T_n\subseteq M`$. Let

~~~math
   J=P_n\Lambda_n,\qquad \Gamma=P_nM,\qquad J'=\pi_{\Gamma^\perp}J .
~~~

Then $\Gamma$ is primitive in $J$, of rank $d-k$, with $`\ln\det\Gamma=\ln\det M-F_n`$, and $J'$ has rank at most $k$. By optimality both $e^{-v}J'$ and $e^v\Gamma^\vee$ are weakly stable, meaning that all their sublattices have determinant at least one. Indeed projected sublattices in the first case lift to trials containing $M$. In the second case each orthogonal quotient of $\Gamma$ lifts to an orthogonal quotient of $M$ with determinant at most $e^v$ per rank.

Let $`Z_P`$ be the sign reading modulo $P$. At fixed $`Z_P`$ all possible values of $Z$ belong to a translate of $2J$, because the remainder quotient is torsion free. Use $`\Theta_D(r)=\sum_{z\in D}\exp(-\|z\|^2/(2r^2))`$. The [Gaussian comparison and coset decomposition](../2026-12-22/a-support-lower-bound-at-the-minimum.md#the-cost-of-extra-relations) give

~~~math
 \begin{aligned}
  \mathsf H(Z\mid Z_P)&\le\frac{\mathbb E\|Z\|^2}{2\sigma^2}+
          \ln\Theta_{2J}(\sigma),
  \\ \Theta_{2J}(\sigma)&\le
       \Theta_{2J'}(\sigma)
       \frac{(2\pi\sigma^2)^{(d-k)/2}}{2^{d-k}\det\Gamma}
       \Theta_{\Gamma^\vee}(1/(\pi\sigma)).
 \end{aligned}
~~~

For a weakly stable lattice $D$ of rank $r$ the [Gaussian bound (2)](../2026-12-18/the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md#a-gaussian-bound-relative-to-the-integer-lattice) gives $`\ln\Theta_D(b)\ll r e^{-c/b^2}`$ for $`0<b\le1`$. For $b\ge1$, Poisson summation gives $`\Theta_D(b)\le b^r\Theta_D(1)`$. Therefore

~~~math
 \ln\Theta_{2J'}(\sigma)\le k\ln(C\sigma e^{-v}),\qquad
 \ln\Theta_{\Gamma^\vee}(1/(\pi\sigma))\ll d e^{-c A^2}.
~~~

In the first term the scale for $e^{-v}J'$ is $A/2$, while for $e^v\Gamma^\vee$ it is $1/(\pi A)$. Subtract the conditional entropy from (2). The $d/2$ in the second moment cost cancels the $d/2$ from the Gaussian entropy. The result is

~~~math
 \begin{aligned}
   S\ge \mathsf H(Z_P)
      &\ge \ln\det M+k\ln(\sqrt{2\pi}\sigma/2)
                             -k\ln(C\sigma e^{-v})-O(Y/A)
      \\ &\ge B_{v-\ln A}(n)-O(Y/A).
 \end{aligned}
~~~

Here the first inequality uses the equality of sign and binary counts, and the last uses $v-O(1)\ge v-\ln A$ to test $M$. Since $v-\ln A\ge u$ eventually, this gives $X\ge (1-O(1/A))Y>0$. Substituting $Y\ll X$ proves (1).

## A polynomial multiple at the full width

For any monic unit polynomial $F$ write $`d_F=\deg F`$, $`H_F=\ln M(F)`$ and $`f_F(n)`$ for the log covolume of its first $n$ shifts. There is a monic unit polynomial $F$ divisible by $P$ with

~~~math
 \boxed{\displaystyle f_F(n)+\tfrac15 d_F\ell\le S+O(s^{1/20}X).}     \tag{3}
~~~

To see this use $v=\ell/4$ in (1). At widths in $[n/2,n]$ the minimizing codimensions are $O(S/v)=o(n)$ by monotonicity in width, and nonincreasing by shift inclusion. Choose the **last** $`i<n`$ in this interval where the codimensions at $i,i+1$ agree. Writing $D$ for their common value gives $n-i\le D+1$ by the strict decreases thereafter. As at the earlier width, the minimizer at $i$ consists of the fitting shifts of one primitive multiple $F$ of degree $D$, with unit endpoints by Jensen. Thus

~~~math
               f_F(i-D)+vD\le B_v(n).
~~~

The log shift volumes are concave from zero, since a new orthogonalization admits the translated preceding test. Hence $`f_F(n)\le f_F(i-D)+O(sD)`$ using $D\ge1$. This proves (3).

## Comparing two global minima

Let $r(n)$ minimize $S/n$ over irreducible polynomials of nontorsion units. Let $t(n)$ minimize $`f_F(n)/n`$ over all monic unit polynomials of degree at most $n$ having at least one nontorsion root. These polynomials can be reducible. Uniformly at small $r=r(n)$, with an absolute $\delta>0$,

~~~math
 \boxed{\displaystyle
    t(n)-r(n)\ll r^{1/20}\big(r(n)-r(2n)\big),\qquad
    r(n)-t(n)\ll t(n)^{1+\delta}.}                                   \tag{4}
~~~

Indeed apply (3) at a minimizer of $r(n)$. The [two-block estimate (1)](../2026-12-19/two-blocks-suffice-for-the-loss-at-a-single-multiplier.md#the-volume-to-be-kept) gives $X\ll n(r(n)-r(2n))$ by testing the same unit at double width. This proves the first assertion. For the second, $t=t(n)$ is now small. Apply the [support upper bound (2) for a minimizing shift polynomial](../2026-12-22/a-summable-degree-cost-at-the-minimum-shift-determinant.md#a-finite-minimization-at-each-width) at a nontorsion root, using $z(1+\ln(1/z))\le1$ for $`0<z\le1`$ with $`z=(t-H_F)/t`$.

In particular $r\sim t$. At dyadic widths $`n_j=2^j`$, $`r_j=r(n_j)`$, $`t_j=t(n_j)`$, the following one-sided estimate holds whenever $`r_j\to0`$,

~~~math
    \sum_{j\ge J}\frac{(t_j-r_j)_+}{r_j^{1+\eta}}
          \ll_\eta r_J^{1/20-\eta}\qquad(0\le\eta<1/20).             \tag{5}
~~~

Integrate $v^{1/20-\eta-1}$ on the disjoint intervals $`[r_{j+1},r_j]`$, using monotonicity by concatenation. The reverse difference in (4) is a pointwise bound. The [earlier upper comparison](../2026-12-22/a-summable-degree-cost-at-the-minimum-shift-determinant.md#what-is-summable) gives an extra logarithmic denominator for its series.

For a nearly minimizing reading, (3) also controls the degree of the whole multiple. If $S\le nr+O(n r^{1+\delta'})$ for any fixed $\delta'>0$, then
$`d_F\ln(1/r)\ll n r^{1+\min(\delta,\delta',1/20)}`$ by (3) and $`f_F(n)\ge nt`$. The [application at changes of minimizer](the-relative-drops-carried-by-two-ordinary-readings.md#the-cost-of-the-joint-reading) uses (3) for the joint reading and (4) for an individual reading.
