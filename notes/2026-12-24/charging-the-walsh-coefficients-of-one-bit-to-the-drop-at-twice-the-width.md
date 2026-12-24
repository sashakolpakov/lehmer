# Charging the Walsh coefficients of one bit to the drop at twice the width

## A bound at every prime without a remainder term

Take any prime $p$, any $x\ne0$ in its field, and independent fair signs $`X_i`$ indexed by the nonnegative integers. Put

~~~math
 \begin{aligned}
 Y_A&=\sum_{i\in A} \frac{1+X_i}{2}\,x^i,\qquad H(A)=\mathsf H(Y_A),
 \\ Y_n&=Y_{[0,n)},\qquad H_n=H([0,n)),\qquad
 u=H_n/n,\qquad \Delta=H_n/n-H_{2n}/(2n).
 \end{aligned}
~~~

Entropy and logs are in nats. Write $`M_n=\mathbb E[X_0\mid Y_n]`$, and let

~~~math
       c(F)=\mathbb E\left[M_n\prod_{i\in F} X_i\right],
               \qquad F\subseteq[0,n),\qquad c_j=c(\{j\}).
~~~

The doubled width uses the **same** prime and multiplier. For every $A\subseteq[0,n)$ with $`m=|A|`$,

~~~math
 \boxed{\displaystyle
   \frac12\sum_{i\in A}
       \sum_{\substack{F\subseteq[0,n)\\ i+F\not\subseteq A}}c(F)^2
       \le H(A)-H_m+2n\Delta .}                                     \tag{1}
~~~

The collection of coefficients is common to all the sets. For small enough $u$, uniformly in $n,p,x$,

~~~math
 \boxed{\displaystyle
    \sum_{j=1}^{n-1} c_j^2
       =2u+O\big(u^2+\sqrt{u\Delta}\big),\qquad
                   \max_{0\le j\lt n}|c_j|\le\sqrt8\,u .}             \tag{2}
~~~

The error term in (2) is only needed to show that the coefficients carry at least a fixed fraction of $u$ when $\Delta/u$ is small. The right side of (1) has no error term. For sufficiently small $u$ and every $A$ with $`H(A)\le H_m`$ we have

~~~math
                 u\min_{1\le j\lt n}|A\mathbin\triangle(A+j)|
                         \ll n\Delta .                              \tag{3}
~~~

Shifts are on the integer line. This is an entropy version of the [overlap estimate for collision probabilities](nearly-minimal-binary-sums-force-many-overlapping-translates.md). It does not require a degree bound, a reduction preserving the binary equalities, or any lower bound on the order of the multiplier.

For example, still assuming $u$ sufficiently small, in the half-length case $m=n/2$ let $N$ be the largest cardinality of a family of such $A$ with pairwise intersections of size at most $3m/4$. Then

~~~math
                        \min(u,(\ln N)/n)\ll \Delta .              \tag{4}
~~~

The cap $u$ may be dropped when $\Delta/u$ is sufficiently small. Below we sum (3)–(4) at entropy minimizers using just the successive decreases of one sequence.

## Reading the bits in order

Put $`I_j=H_j-H_{j-1}`$, with $`H_0=0`$. The number $`I_j`$ is the information about $`X_0`$ from $`Y_j`$, since conditioning on $`X_0`$ leaves a translate of a rescaled shorter sum. The increments decrease weakly by adding independent noise. In particular

~~~math
       0\le H_n-n I_n\le2H_n-H_{2n}=2n\Delta,\qquad
                 I_k-I_n\le 2n\Delta/k \quad(1\le k\le n).
                                                                    \tag{5}
~~~

For $J\subseteq[0,n)$ containing zero let $`M(J)=\mathbb E[X_0\mid Y_J]`$. Equivalently, it is the conditional mean given $`Y_n`$ and all the signs outside $J$ in the word. The information about $`X_0`$ under this richer observation is the expectation of

~~~math
       \phi(M(J)),\qquad
       \phi(t)=\tfrac12\big((1+t)\ln(1+t)+(1-t)\ln(1-t)\big)
~~~

with the continuous endpoint convention. Since $\phi(t)-t^2/2$ is convex and $`\mathbb E[M(J)\mid Y_n]=M_n`$,

~~~math
 \mathsf I(X_0;Y_J)-I_n
      \ge\tfrac12\mathbb E(M(J)-M_n)^2
      \ge\tfrac12\sum_{F\not\subseteq J}c(F)^2 .                    \tag{6}
~~~

The second step uses orthogonality of the sign products since $M(J)$ is a function of only the retained signs. In the chain rule for $H(A)$ reveal the selected bits from left to right. After removing the earlier bits and dividing by $x^i$ the term at $i$ is the information for $J=(A-i)\cap[0,n)$. Thus (6) gives the left side of (1) at most $`H(A)-m I_n`$. Apply $`H_m-m I_n\le H_n-n I_n`$ and (5).

For the upper estimates in (2), $\phi(t)\ge t^2/2$ gives $`\mathbb E M_n^2\le 2I_n\le2u`$. For any site $j$ the information about $`X_j`$ is at most $`I_{\lceil n/2\rceil}\le 2u`$. Indeed one of the two intervals having $j$ as endpoint has at least $\lceil n/2\rceil$ positions, and discarding independent noise can only increase the information. The information at either endpoint of a consecutive interval is its last entropy increment. Apply Cauchy–Schwarz to $`c_j=\mathbb E[M_n\,\mathbb E(X_j\mid Y_n)]`$.

## A shorter list that retains the first bit

We prove the lower bound in (2). Write $\rho=\sqrt{\Delta/u}$. It suffices to treat $\rho$ smaller than a sufficiently small absolute constant. Also $`2n\Delta\ge I_1-I_n\ge\ln2-u`$, so $\rho n$ tends to infinity as $u\to0$. Put $L=\ln(1/u)$.

We will use an auxiliary polynomial $G$ of degree $d$ at a width $w$ with $\rho n\le w\le2\rho n$. Write $`Z_k`$ for the remainder of the binary polynomial of length $k$ modulo $G$ over the rationals. The needed properties are

~~~math
 \begin{gathered}
   G\in\mathbb Z[T]\text{ monic},\qquad |G(0)|=1,\quad G(x)=0\bmod p,
        \qquad 1\le d\ll wu/L,
   \\ D_w\ll wu,\qquad
   \mathsf H(Z_w\mid Y_w)\ll d\exp(-c/u^2),
 \end{gathered}                                                       \tag{7}
~~~

where $`D_k`$ for $k\ge d$ is the log covolume of the lattice generated by the $k-d$ fitting coefficient shifts of $G$. In particular $`Y_k`$ is always determined by $`Z_k`$.

Here are the details for (7). At width $k$, write $`\Lambda_k`$ for the lattice of integer coefficient vectors vanishing at $x\bmod p$. At price $t$ minimize

~~~math
        C_t(k)=\min_{M\subseteq\Lambda_k}
                \big(\ln\det M+t(k-\mathrm{rank}\,M)\big).
~~~

Use Euclidean covolumes in the spans, and the largest minimizing rank. For $k$ between $\rho n/2$ and $2\rho n+1$, (5) implies $`H_k\le k u+2n\Delta\ll ku`$. The [binary comparison (1)](../2026-12-18/the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md) gives $`C_{t_0}(k)\le48 H_k`$ for $`t_0=\ln\sqrt2`$. This is below $\ln p$ since $nu\le\ln p$ and $\rho$ is sufficiently small.

Use the [minimizing span and consecutive width argument](../2026-12-18/exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md#the-minimizing-spans), for which only $x\ne0$ and cost below $\ln p$ are needed here. The minimizing lattice has positive rank and positive codimension $O(ku)$. The codimension decreases weakly with width. Thus two consecutive codimensions agree in the first half range $[\rho n/2,\rho n]$. At the earlier width $k$ of this pair, writing $d'$ for this codimension, the [disjoint block determinant estimate (6)](../2026-12-18/exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md#a-bound-for-the-slope-at-the-original-width) gives

~~~math
                  (d'/2)\ln\lfloor k/d'\rfloor\le C_{t_0}(k),
~~~

so $d'\ll ku/L$. Hence throughout $[\rho n,2\rho n+1]$ we may raise the price to $L$ and still have $`C_L(k)\ll ku`$, by testing the previous optimizer. This too is below $\ln p$ for sufficiently small $\rho$. The same consecutive width argument now supplies $w$ as above where the optimizer of codimension $d$ is generated by the fitting shifts of a primitive integral polynomial $G$ of degree $d$ with $G(0)\ne0$ and $G(x)=0\bmod p$. We have $`d\le C_L(w)/L`$ and $`D_w\le C_L(w)`$. Orthogonalizing the shifts from either end bounds $`(w-d)\ln\max(|G(0)|,|\mathrm{lc}(G)|)`$ by $`D_w`$. Thus both endpoint coefficients have absolute value one, and we take the leading one positive.

Finally $`Z_w`$ is equivalent to the orthogonal projection of the bits off the optimizing span. The projection of $`\Lambda_w`$ off this span, scaled by $e^{-L}$, is weakly stable by optimality, meaning every sublattice has covolume at least one. The [entropy loss bound (4)](../2026-12-23/the-rank-and-the-common-factor-from-one-entropy-increment.md#two-halves-pay-for-the-same-projection) gives the last estimate in (7) since $e^{2L}=1/u^2$.

## Transferring the linear coefficients

Let $`v_i`$ be the integral coefficient vector of $T^i$ modulo $G$ and put $`B_k=\sum_{i<k}v_i v_i^{\mathsf T}`$. For $k\ge d$,

~~~math
                 D_k=\tfrac12\ln\det B_k,\qquad
                 H_k\le \mathsf H(Z_k)\le D_k+O(d).
~~~

Indeed the matrix with columns $`v_i`$ has the form $`[I_d\ R]`$. Its integer kernel has basis the columns of $`[-R^{\mathsf T}\ I_{k-d}]^{\mathsf T}`$ and is also generated freely by the fitting shifts of $G$ by monic division. Use $\det(I+RR^{\mathsf T})=\det(I+R^{\mathsf T}R)$. For the entropy bound add independent uniform noise on the centered unit cube in $\mathbb R^d$. This preserves the entropy as differential entropy since the shifted cells have disjoint interiors and volume one. The covariance is $`B_k/4+I_d/12\preceq B_k/3`$, so the Gaussian bound gives the claim.

For $k>d$ let $`\gamma_k=D_k-D_{k-1}`$. These numbers decrease weakly, since each additional shift can use the translates of the previous orthogonalization coefficients. Thus

~~~math
            nu=H_n\le D_w+(n-w)\gamma_w+O(d),
                \qquad \gamma_w\ge u-O(\rho u).                      \tag{8}
~~~

Let $`\widetilde M_k=\mathbb E[X_0\mid Z_k]`$, and let $`P_1`$ project in the probability space onto the linear span of $`X_0,\ldots,X_{n-1}`$. For every $w/2\le k\le w$,

~~~math
 \|P_1\widetilde M_k\|_2^2\ge
       v_0^{\mathsf T} B_k^{-1}v_0
       =1-e^{-2\gamma_k}\ge 2u-O(\rho u+u^2).                         \tag{9}
~~~

Indeed the first quadratic form is the squared norm of the linear least squares prediction of $`X_0`$ from $`Z_k`$. The projection of $`\widetilde M_k`$ on those centered linear observations equals that of $`X_0`$ on them. To get the equality, remove the first column. Multiplication by $T$ modulo $G$ is unimodular, so the new Gram determinant is $`\det B_{k-1}`$. Now use the rank-one determinant identity and (8).

The information increments $`\widetilde I_k`$ at $G$ satisfy $`\widetilde I_k-I_k\ge\tfrac12\|\widetilde M_k-M_k\|_2^2`$ by convexity as in (6), since $`Z_k`$ determines $`Y_k`$. Their differences sum through $w$ to $`\mathsf H(Z_w\mid Y_w)`$. By (7) we can therefore fix a $k$ in the range of (9) with

~~~math
       0\le\widetilde I_k-I_k\ll (d/w)\exp(-c/u^2)\ll u^3 .
~~~

We have $`I_k\le u+O(\rho u)`$ by (5). Use (6) at the prefix $[0,k)$ and the last display to get

~~~math
        \|M_k-M_n\|_2^2\ll\rho u,\qquad
        \|\widetilde M_k-M_k\|_2^2\ll u^3 .
~~~

The nonlinear part of $`\widetilde M_k`$ has squared norm $O(\rho u+u^2)$ by (9) and $`\|\widetilde M_k\|_2^2\le2\widetilde I_k`$. Thus the nonlinear part of $`M_n`$ has the same squared norm bound. To bound its full norm from below, the squared norms in these two comparisons **subtract**. Indeed each less informative conditional mean is the projection of the more informative one, as in (6). Explicitly,

~~~math
       \|M_n\|_2^2=\|\widetilde M_k\|_2^2
               -\|\widetilde M_k-M_k\|_2^2-\|M_k-M_n\|_2^2 .
~~~

For the second difference use that $`M_k`$ is the conditional mean given $`Y_n`$ and the bits from $k$ onward. This retains the error $O(\rho u+u^2)$ of (9). Subtracting the nonlinear part and $`c_0^2=O(u^2)`$ proves (2).

## A shift distribution measured at the given prime

Assume $u$ sufficiently small. If $\Delta/u$ is sufficiently small too, use the probability distribution on $`1\le j<n`$ proportional to $`c_j^2`$. By (2) its largest weight is $O(u)$. Keeping only singleton frequencies in (1) gives

~~~math
       u\,\mathbb E_j|A\mathbin\triangle(A+j)|
           \ll H(A)-H_m+2n\Delta .                                  \tag{10}
~~~

Indeed for each shift the number of sites in $A$ which leave $A$ is half the symmetric difference. This proves (3) for a small drop. It also gives (4) without the cap by the [sampling proof of the packing bound](nearly-minimal-binary-sums-force-many-overlapping-translates.md#recovering-the-set-from-few-of-its-positions) with $H=u$ and $D=O(n\Delta)$. That proof needs only the shift mass bound and (10), with ordinary integer shifts. For larger $\Delta/u$ use $`|A\mathbin\triangle(A+j)|\le2m`$ in (3) and the cap in (4).

For an algebraic unit one may alternatively pass (6) to the limit directly. With $x$ replaced by that unit, the fields generated by $`Y_n`$ and all later bits decrease with $n$. Their conditional means $`M_n`$ converge in squared mean to $`M_\infty`$, since their pairwise squared distances telescope by orthogonality. With $`u_\infty=\lim H_n/n`$ and $`\widehat M_\infty(F)`$ the sign coefficients on finite subsets of the one-sided sequence, the exact estimate becomes

~~~math
  H(A)-|A|u_\infty\ \ge
      \ \tfrac12\sum_{i\in A}\sum_{i+F\not\subseteq A}
                                   \widehat M_\infty(F)^2 .
~~~

This uses (6) before replacing the last increment by a finite-width bound. All terms on the right are nonnegative.

## A summable test on dyadic widths

At $n=2^j$ consider either of two finite experiments. Use primes of bit length $N=n^3$ in the first, $N=n$ in the second, in both cases with $`\mathop{\mathrm{ord}}_p(x)\ge N`$. Minimize $`u=H_n/n`$ over the inputs and use $m=n/2$. For each minimizing input form the maximum of

* $`u\min_{1\le k<n}|A\mathbin\triangle(A+k)|/n`$, maximized over $m$-sets $A\subseteq[0,n)$ with $`H(A)\le H_m`$,
* $`\min(u,(\ln N_*)/n)`$, where $`N_*`$ is the largest family of such sets with intersections at most $3m/4$ in pairs.

Let $`R_j`$ be the largest result over all minimizing inputs in the experiment. Put $L=\ln(1/u)$.

Suppose uniform exponential growth of the ordinary binary supports fails. Let $`s_j`$ be the algebraic minimum of the fair entropy per position at width $2^j$ over nontorsion algebraic units and let $`\ell_j=\ln(1/s_j)`$. Then $`s_j`$ decreases weakly to zero by the [entropy minimum comparison](../2026-12-23/a-change-of-minimizer-for-the-shannon-entropy-of-one-binary-word.md#entropy-and-the-height-at-the-initial-minimum). We claim that

~~~math
             u=s_j,\qquad R_j\ll s_j-s_{j+1}                         \tag{11}
~~~

for every sufficiently large $j$ in the first experiment. In the second experiment (11) holds outside a set $\mathcal E$ with $`\sum_{j\ge J,\,j\in\mathcal E}1/j\ll1/\ell_J`$.

For $N=n^3$ every minimizing partition lifts at width $n$ by the same comparison. Its unit has small log measure and degree less than $n$, so all binary equalities lift through $2n$ too. Indeed a nonzero difference there has log absolute norm at most $`2n\ln M(\beta)+n\ln(2n)<\ln p`$. For $N=n$ use the [exact entropy comparison (17)–(20)](../2026-12-23/a-common-divisor-at-nearly-the-full-joint-depth.md#exact-hasse-readings-for-entropy-minimizers) with multiplicity one. Its width range $`c n/s_j`$ includes $2n$ eventually and the coefficient one-norm allowance includes $2n$. Thus in each case $`H_{2n}/(2n)\ge s_{j+1}`$. This proves (11) by (3)–(4).

In particular, with $`B_j=R_j/(u L^2)`$, for sufficiently large $J$,

~~~math
 \boxed{\begin{aligned}
       N=n^3\qquad &\sum_{j\ge J}R_j\ll s_J,\qquad
                     \sum_{j\ge J}B_j\ll 1/\ell_J,
       \\ N=n\qquad  &\sum_{j\ge J}\min(1/j,B_j)\ll 1/\ell_J .
 \end{aligned}}                                                       \tag{12}
~~~

For the weighted sums use $`(s_j-s_{j+1})/(s_j\ell_j^2)\le\int_{s_{j+1}}^{s_j}dt/(t\ln^2(1/t))`$ once $`s_j`$ is small. The integral telescopes, and for the smaller primes charge the exceptional indices by $1/j$.

Consequently in the original $n$-bit prime cycle it suffices to exhibit at every sufficiently large index in a set of divergent reciprocal sum, at some entropy minimizer, one of the following.

* The rate $u$ is at least an absolute $`u_0>0`$.
* A half-size set with entropy at most $`H_m`$ differs from every positive translate in at least $n L^2/j$ sites.
* At least $\exp(nu L^2/j)$ half-size sets of entropy at most $`H_m`$ have pairwise intersections of size at most $3m/4$, with $L^2\le j$.

Under failure the first alternative can hold only on the exceptional indices and the other two give $`\min(1/j,B_j)=1/j`$. In the $n^3$-bit experiment it would even suffice to force divergence of $`\sum B_j`$ without truncation. These positive constructions remain open.
