# Two successive selections of binary sites

## Trading a fraction of the loss for fewer sites

Use the [ordinary binary count and native excess](the-size-of-a-sparse-subset-in-terms-of-the-two-block-loss.md#a-bound-linear-in-the-log-count-at-small-losses) at any winning input. Thus $S$ and $Z$ are the log count and two-block loss at length $n$, $s=S/n$, $\ell=\ln(1/s)$, and $`0<X\ll Z`$ with $X\le S$. For $I\subseteq[0,n)$ let $`A_I`$ be the binary subset sums on $I$ and $`Z_I`$ the two-block loss using the same sites shifted by $n$ in the second block. All intervals of sites contain only integers.

**Theorem.** For all sufficiently small $s$ and all real $1\le R\le s^{-1/20}$, there is a single $I$ such that

~~~math
 \boxed{\begin{aligned}
     |I|&\ll S+\frac{\sqrt{nX}}{R},
     \\ S-\ln|A_I|&\ll \frac{\ln\ell+\ln R}{\ell}\,X,
     \\ |Z_I-Z|&\ll \frac{\ln\ell+\ln R}{\ell}\,Z .
 \end{aligned}}                                                        \tag{1}
~~~

All constants are absolute. This uses two nested recurrences at different widths. Each extension of a prefix uses the [weighted selection](keeping-the-ordinary-count-on-a-sparse-binary-subset.md#a-different-weight-at-each-site) with a smaller random perturbation. We allow a loss of order $\ln(R\ell)$ per dimension in the entropy, and account for the intermediate quotient.

For example, given any fixed $\varepsilon>0$, one can take $\xi>0$ depending only on $\varepsilon$ so that $`|I|\ll n s^{1/2+\xi}`$ and $`|Z_I-Z|\le\varepsilon Z`$ for sufficiently small $s$. One may instead take $R=\exp(\sqrt\ell)$ for $`|I|\ll S+\sqrt{nX}\exp(-\sqrt\ell)`$ and $`|Z_I-Z|\ll Z/\sqrt\ell`$. These bounds apply to every minimizing length with small rate, even when a large part of the total logarithmic drop occurs at very few lengths. The [one-step result](the-size-of-a-sparse-subset-in-terms-of-the-two-block-loss.md) gives a stronger error for a larger set of sites.

## Two widths at the same price

Work in the winning algebraic unit, using the [partition transfer through twice the width](a-supporting-line-at-every-ordinary-minimum.md#a-single-polynomial-and-its-quotient-volume) for a prime winner. Take $M,H,k,Y$ as in the [single selection](the-size-of-a-sparse-subset-in-terms-of-the-two-block-loss.md#modifying-the-weighted-selection). Thus $M$ minimizes log covolume plus $u=\ln\sqrt2$ times codimension in the integer kernel $\Lambda$ of the reading at length $n$, with greatest rank in ties. Its codimension is $k$, and $H$ is the log measure of the primitive polynomial gcd of its rows. We use

~~~math
       X=S-nH,\quad Y=\ln\det M+uk-nH,\quad
          1\ll Y\ll X,\qquad k\ell\ll s^\rho X
~~~

for some absolute $\rho>0$. Put

~~~math
       t=\sqrt{Y/n},\qquad \lambda=64s+Rt,\qquad
        \mu=64s+t/R,\qquad
        l_1=\lceil64Y/\lambda\rceil,\quad l_2=\lceil64Y/\mu\rceil.
~~~

We have $64s\le\mu\le\lambda\ll s^{9/20}$, $\lambda/\mu\le R^2$ and $`l_2\ll R\sqrt{nY}=o(n)`$.

Use **the same price $\lambda$** at the following two ranges of widths, always taking greatest rank in ties. Take a pair of consecutive widths $w,w+1$ of equal optimizing codimension in $`[l_1,2l_1]`$ and another pair $v,v+1$ in $`[4l_2,8l_2]`$. Indeed at each such width $a$ the cost is at most $Y+aH$ by the [ordinary cost bound](a-growing-lattice-penalty-paid-by-every-ordinary-binary-count.md#the-early-lattice-and-the-error-scale). Thus the codimension is at most $2a/64$ and is nonincreasing by nesting. Both costs are $O(Y)$.

At $w$ and $v$ the respective optimizing lattices consist of all fitting multiples of monic unit polynomials $`Q_1,Q_2`$ of degrees $`d_1,d_2`$. Here and below use the [consecutive width argument](keeping-the-ordinary-count-on-a-sparse-binary-subset.md#changing-the-width-of-the-recurrence). Write $`T_i(a)`$ for the fitting multiples of $`Q_i`$ at width $a$, $`F_i(a)`$ for their log covolume, and $`P_i(a)`$ for orthogonal projection off their span in $`d_i`$ orthonormal coordinates. By nesting, $`Q_2\mid Q_1`$, $`T_1(v)\subseteq T_2(v)`$ and $`T_2(n)\subseteq M`$. In particular $`d_2\le d_1`$.

Put $`(a_1,a_2)=(w,v)`$, $`(b_1,b_2)=(v,n)`$ and $`(\lambda_1,\lambda_2)=(\lambda,\mu)`$. We need the bounds

~~~math
 \begin{aligned}
   d_i\ell&\ll Y,\qquad
   F_i(a_i+1)-F_i(a_i)\ll \lambda_i,
   \\ \max_j\|P_i(b_i)e_j\|^2&\ll\lambda_i .
 \end{aligned}                                                        \tag{2}
~~~

The log measure is $`O(Y/a_i)=O(\lambda_i)`$ by Jensen, forcing unit endpoints. The same upper bound on the increment at $`a_i`$ follows by concavity of the log volume in the number of shifts and $`a_i-d_i\gg a_i`$. For the endpoint use the residual of the shift starting at the first site after projection off the other shifts in width $`a_i+1`$. Its first coefficient is a unit, and its log norm is $`F_i(a_i+1)-F_i(a_i)`$. The same holds from the other end. Thus each column starting a relation can be expressed by subsequent columns with squared coefficient norm $`O(\lambda_i)`$ when at least $`a_i`$ later columns remain. At widths at least $`2a_i+2`$ the squared column norms of the projection are $`O(\lambda_i)`$, using one of the two endpoints. This also proves the degree estimate by Hadamard at width $`2a_i+2`$, where the projected integer lattice has covolume $`\exp(-F_i(2a_i+2))`$ with $`F_i(2a_i+2)\ll Y`$ and $`\ln(1/\lambda_i)\gg\ell`$. Since $`w+1\le2l_1`$ and $`v\ge4l_2`$, we have $v\ge2w+2$. The other width satisfies $n\ge 2v+2$ eventually. This proves (2).

## Selecting sites from right to left

All words will be suffixes of the final word of length $n$. We first pass from width $w$ to $v$, then from $v$ to $n$. Keep the initial suffix of length $w$ in full. In advance prescribe any additional set $L$ of sites to be kept.

Use a large absolute constant $K$, and write $`p_i=K\lambda_i`$. In extension $i$ write $`f_j`$ for the columns of $`P_i(b_i)`$ at the respective sites. At each newly considered site let

~~~math
                   p_{ij}=p_i+\|f_j\|/R .
~~~

These numbers are at most $1/2$ by (2) once $s$ is small. Assign weight $2$ to each site in the original suffix of length $w$. On passing from the first to the second extension, double every weight already assigned. New retained sites in extension $i$ get weight $`1/p_{ij}`$.

Here is the backwards test in each extension. Write $C'$ for the sum of weighted $`f_j f_j^{\mathsf T}`$ on the retained sites already processed, $Q'$ for the unweighted sum of $`f_j f_j^{\mathsf T}`$ on **all** sites already processed, and $D=C'-Q'$. Start with the preceding suffix. We have $D\succeq Q'\succ0$ at the start. For the first extension this is immediate. For the second it follows from $C'\succeq Q'$ at the end of the first, by doubling the weights. Indeed the restriction of $`P_2(n)`$ to the last $v$ columns factors through $`P_1(v)`$ by divisibility, so congruence with the corresponding matrix preserves this comparison. Its rank is $`d_2`$ by the unit endpoints.

Keep a new site if prescribed or if $`f_j^{\mathsf T}D^{-1}f_j>p_{ij}`$. As in the [weighted determinant test](keeping-the-ordinary-count-on-a-sparse-binary-subset.md#a-different-weight-at-each-site), the log determinant increases by at least $\ln(3/2)$ on a strict test and decreases by at most $`2p_{ij}`$ on a skip. It never decreases at a retention. The initial log determinant is at least $`2(F_i(a_i)-F_i(b_i))`$ by the [suffix determinant identity](../2026-12-22/a-support-lower-bound-at-the-minimum.md#rounding-a-prescribed-center), because restriction of $`P_i(b_i)`$ to the last $`a_i`$ sites has the form

~~~math
          R_i P_i(a_i),\qquad
          \|R_i\|\le1,\qquad \ln|\det R_i|=F_i(a_i)-F_i(b_i).
~~~

The final $D$ is at most $`2p_i^{-1}`$ times the identity by the weights. The number of strict tests firing is therefore

~~~math
       O\left(b_i\lambda_i+\frac{\sqrt{b_i d_i}}R+d_i\ell\right).      \tag{3}
~~~

Indeed the increment in (2) controls $`F_i(b_i)-F_i(a_i)`$ by concavity, and $`\sum_j\|f_j\|^2=d_i`$. At every step the ordinary unweighted sum on retained sites dominates $`(p_i/2)Q'`$. Thus any retained new column is expressible by later retained columns with squared coefficient norm $`O(\lambda_i/p_i)`$, by the least squares formula and the endpoint estimate in (2). Choose $K$ so large that this is at most $67/3200$.

Consequently, for $`|L|\le4n\mu`$ the final set $I$ satisfies

~~~math
            |I|\ll w+n\mu+v\lambda+\sqrt{nY}/R+Y
                    \ll S+\sqrt{nY}/R .                             \tag{4}
~~~

Here $w\ll\sqrt{nY}/R$ and $v\lambda\ll YR^2\ll\sqrt{nY}/R$ since $R^3t\ll s^{7/20}$.

At the end of extension $i$ let $C'$ refer to the full weighted Gram matrix in that extension, so $`C'\succeq I_{d_i}`$. For each retained site of weight $`c_j`$ use row $`c_j f_j^{\mathsf T}(C')^{-1}`$ in a right inverse $`D_i`$ of $`P_i(b_i)`$, with zero rows elsewhere. All row norms are at most $2R$, and in the original suffix they are $O(\sqrt\lambda)$. Indeed on old sites in the second extension the new column is a contraction of the original one by the factorization above, since $`P_1(v)`$ has orthonormal rows. Also the sum of squared row norms is at most $`2d_i/p_i`$ by $`c_j\le 2/p_i`$.

## An entropy estimate for the initial suffix

Put $`D_* =Y/\ell`$. We first need the following assertion on the full suffix at width $w$. For any center $b$ there with $`\|b\|_\infty\le s^{1/10}`$, there is a distribution of signs $a$ such that $`Z'=P_1(w)a`$ satisfies

~~~math
      \mathbb E\|Z'-P_1(w)b\|^2\ll D_*,
           \qquad \mathsf H(Z')\ge F_1(w)-O(D_*).                   \tag{5}
~~~

For this step take $`Q_1`$ itself as the polynomial defining the binary reading at width $w$. Its log support $\widetilde S$ is $O(Y)$. Indeed the initial unit cells at the distinct remainders fit in twice the remainder zonotope, so Cauchy–Binet and complementary minors give

~~~math
        \widetilde S\le F_1(w)+d_1\ln2+
                               \tfrac12\ln\binom{w}{d_1}\ll Y
~~~

by $`d_1\ll Y/\ell`$ and $w\ll Y/s$. Moreover $\widetilde s=\widetilde S/w\ge s/2$ by concatenating these shorter words to cover the original reading. Thus $s/2\le\widetilde s\ll\lambda$.

Apply the [early recurrence and biased suffix argument](a-growing-lattice-penalty-paid-by-every-ordinary-binary-count.md#the-early-lattice-and-the-error-scale) at this new input with parameter $\widetilde B=\widetilde s^{-1/12}$. Its cost $\widetilde Y\ll\widetilde S\ll Y$, its early polynomial has degree $`e\ll\widetilde Y/\ln(1/\widetilde s)\ll D_*`$, and its lattice of fitting multiples at width $w$ is contained in $`T_1(w)`$. Denote its width-$`w`$ projection by $P'$ and log covolume by $F'$. We claim the same assertions as (5) with $P',F'$ in place of $`P_1(w),F_1(w)`$.

Here are the details with a single Gaussian of scale one. Take $X'$ standard normal in dimension $e$, conditioned on $`\|(P')^{\mathsf T} X'\|_\infty\le \widetilde\kappa/4`$ with $\widetilde\kappa=\widetilde B^{-1/2}$. Its second moment is at most $e$ and its differential entropy is at least $-O(e)$ by the [strip estimate (9)](../2026-12-22/a-support-lower-bound-at-the-minimum.md#two-scales-of-random-means). The projection columns have squared norms at most $2\widetilde B^{-8}$. Add $(P')^{\mathsf T}X'$ to $b$, which has norm in the maximum metric at most $\widetilde\kappa/4$ before this addition by $\widetilde s\ge s/2$. Round the prefix by the [triangular argument (8)](../2026-12-22/a-support-lower-bound-at-the-minimum.md#rounding-a-prescribed-center), and take independent signs with the prescribed perturbed means on the inner suffix. Its log covolume $`F'_{\rm end}`$ gives conditional entropy at least $`F'_{\rm end}-O(e+\widetilde Y/\widetilde B)`$ by the cited biased suffix calculation. The error $P'a-P'b-X'$ after applying the inverse suffix map has mean square $O(e)$ by rounding and the centered suffix variance. Thus the mutual information about $X'$ is at least $`F'-F'_{\rm end}-O(e)`$ by Gaussian maximum entropy and the determinant of the suffix map. This proves the claim since $`\widetilde Y/\widetilde B\ll D_*`$.

To pass to $`P_1(w)`$, at fixed coarser reading the possible $P'a$ lie in one coset of $2\Gamma$, where $`\Gamma=P'T_1(w)`$. Its log covolume is $`F_1(w)-F'`$ by monic division. Every orthogonal quotient of $`T_1(w)`$ has determinant at most $e^\lambda$ per rank by optimality, so $e^\lambda\Gamma^\vee$ has every sublattice determinant at least one. The centered Gaussian sum on $2\Gamma$ at unit scale is at most $C^e/\det\Gamma$ by Poisson summation and the [weakly stable Gaussian bound (2)](../2026-12-18/the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md#a-gaussian-bound-relative-to-the-integer-lattice). The sum on a translate is at most this. By comparison of conditional entropy with this Gaussian centered at $P'b$, the entropy cost of the projection is at most $`F'-F_1(w)+O(D_*)`$. The moment can only decrease by the orthogonal projection. This proves (5).

## Passing through the two extensions

For a center $b$ supported on the retained sites at the final width with $`\|b\|_\infty\le s^{1/10}/4`$, we construct a random vector $a$ of signs on $I$ and zeros elsewhere such that $`Z'=P_2(n)a`$ satisfies

~~~math
 \begin{aligned}
  \mathbb E\|Z'-P_2(n)b\|^2&\ll D_*,
  \\ \mathsf H(Z')&\ge F_2(n)-O\big(D_*\ln(R\ell)\big).
 \end{aligned}                                                         \tag{6}
~~~

In extension $i$ use a normal vector $`X_i`$ of covariance $`\sigma^2 I_{d_i}`$ with $\sigma=1/(R\ell)$ conditioned on the strips
$`\|D_i X_i\|_\infty\le1/256`$ and the stricter bound $s^{1/10}/4$ on the original suffix of length $w$. Its second moment is at most $`d_i\sigma^2`$ and

~~~math
               \mathsf h(X_i)\ge -O\big(d_i\ln(R\ell)\big).
~~~

Indeed the strip exponents are at least a constant times $\ell^2$ on the first group and $s^{1/5}/(\lambda\sigma^2)\gg\ell^2$ on the second. By the Gaussian correlation inequality, summing the individual negative log probabilities bounds the total negative log probability. For a squared row norm $`x\le x_0`$ use $`e^{-c'/x}\le(x/x_0)e^{-c'/x_0}`$ when $`x_0\le c'`$. With $`x_0=4R^2`$ or $C\lambda$ and the total squared row norm bound $`2d_i/p_i`$, this costs $`O(d_i)`$ since $`p_i,\lambda\gg s`$. The entropy bound follows directly from the maximum density of the conditioned normal. The second moment bound follows by radial conditioning on a symmetric convex set.

At width $`b_i`$ take the prescribed center and add $`D_i X_i`$. Apply the [triangular rounding step](keeping-the-ordinary-count-on-a-sparse-binary-subset.md#rounding-on-the-retained-sites) to the retained sites of the new prefix. Its hypotheses hold since the new relations have squared tail at most $67/3200$ and each perturbed prefix coordinate is bounded by $s^{1/10}/4+2/256\le1/32$. Indeed the center supplied to the first extension may already include the second perturbation. On the original suffix the two perturbations and the initial center together remain bounded by $s^{1/10}$.

On the preceding suffix use the available law with the perturbed center restricted to it. Initially this is (5). In the second extension it will be the first extension after projecting to $`P_2(v)`$. All choices can be made measurably by taking the first admissible rounding in fixed orders, then using the indicated random signs. For clarity these laws are sampled from the outside in. The final extension first chooses $`X_2`$, and calls the preceding law with the resulting center. The first extension then chooses $`X_1`$ and calls (5).

Let $c$ be the center before the current perturbation and write $`Z_i'=P_i(b_i)a`$ at the current width. The error
$`R_i^{-1}(Z_i'-P_i(b_i)c-X_i)`$ is the preceding suffix error plus the prefix rounding error of norm at most $`51\sqrt{d_i}`$. Thus its second moment is $`O(D_*)`$. This also bounds the untransformed second moment about $`P_i(b_i)c`$, since $`\|R_i\|\le1`$ and $`d_i\ll D_*`$. Conditional on $`X_i`$ the suffix entropy is retained by invertibility of $`R_i`$. Moreover

~~~math
 \begin{aligned}
    \mathsf I(X_i; Z_i')
      &\ge \mathsf h(X_i)-\ln|\det R_i|
                  -\tfrac{d_i}2\ln(C D_*/d_i)
      \\ &\ge F_i(b_i)-F_i(a_i)-O\big(D_*\ln(R\ell)\big).
 \end{aligned}
~~~

The first line uses Gaussian maximum entropy for the transformed estimation error, and the second uses $`d_i\ln(C D_*/d_i)\ll D_*`$. These inequalities are uniform in each admissible fixed center $c$.

At the intermediate width $v$, project $`P_1(v)`$ to $`P_2(v)`$. The same conditional Gaussian comparison as after (5), with $`\Gamma=P_1(v)T_2(v)`$, costs at most $`F_1(v)-F_2(v)+O(D_*)`$. Indeed the coarser lattice $`T_2(v)`$ minimizes at price $\lambda$ at this very width. The input moment estimate persists under projection. Adding the two entropy gains to (5) and subtracting this intermediate cost proves (6).

## Integration over centers and the weighted error

Take orthogonal projection $E$ off the span of $M$. Let $`K_0=E[-1/2,1/2]^n`$, $J=E\Lambda$, $`V=\mathop{\mathrm{vol}}(K_0\bmod J)`$ and $\beta=\mu s^{1/10}/4$. Choose $U$ uniformly on $`\beta K_0\bmod 2J`$ and take a measurable lift $`b_*(U)`$ in the cube of side $\beta$ centered at zero, with $`E b_*(U)=U\bmod 2J`$. By the [sampling and volume argument](keeping-the-ordinary-count-on-a-sparse-binary-subset.md#choosing-extra-sites-to-recover-the-volume), $\mathsf h(U)\ge\ln V+k\ln\beta$ and there is a prescribed set $L$ with $`|L|\le4n\mu`$ for which

~~~math
       b_j(U)=\mu^{-1}\mathbf 1_{j\in L}b_{*,j}(U),\qquad
       \mathbb E_U\|P_2(n)(b(U)-b_*(U))\|^2
                     \le \beta^2 d_2/\mu .
~~~

Indeed sample sites with probability $\mu$ and apply Markov's inequality to the size and to the mean square correction. The sparse center has maximum norm at most $s^{1/10}/8$. With this $L$ use (4) and then (6) given $U$. The mean square bound about the original center $`P_2(n)b_*(U)`$ is still $`O(D_*)`$.

Apply the [integrated posterior bound (6)](keeping-the-ordinary-count-on-a-sparse-binary-subset.md#recovering-the-count-in-the-original-reading) with Gaussian scale one. To spell out the costs, at fixed binary reading the possible $Z'$ belong to one translate of $`2P_2(n)\Lambda`$. The Gaussian weight centered at $`P_2(n)b_*(U)`$, summed in that coset and integrated over the center domain with quotient volume, is at most

~~~math
          \exp\big(F_2(n)-\ln\det M+O(d_2)\big).
~~~

This follows by unfolding the $k$ center directions and summing over the fiber lattice $`2P_2(n)M`$, whose undoubled covolume is $`\det M\exp(-F_2(n))`$. The dual of the undoubled lattice scaled by $e^u$ is weakly stable by optimality. Therefore the conditional entropy of $(U,Z')$ at given binary reading is at most the displayed exponent plus $`O(D_*)`$ by the moment bound. Subtracting this from $\mathsf h(U)+\mathsf H(Z'\mid U)$ gives

~~~math
       \ln|A_I|\ge\ln\det M+\ln V-O(k\ell+D_*\ln(R\ell)).
~~~

Since $S\le\ln\det M+\ln V+k\ln2$ and $k\ell\ll s^\rho X$, this proves the count estimate in (1). The [fiber argument (7)](keeping-the-ordinary-count-on-a-sparse-binary-subset.md#consequences-for-the-loss) gives the stated estimate for $`Z_I`$. This completes the proof.

Finally let $`s_j`$ denote the minimizing rate at $`n_j=2^j`$ and take a fresh winner at every length. If $`s_j\to0`$, for $`R=\exp(\sqrt{\ln(1/s_j)})`$ and sufficiently large fixed $`J_0`$,

~~~math
     \sum_{j=J_0}^m\frac{|Z_{I_j}-Z_j|}{n_j s_j}
          \ll \sqrt{\ln(1/s_{m+1})}
           =o\left(\sum_{j=J_0}^m\ln(s_j/s_{j+1})\right),             \tag{7}
~~~

where $`Z_j`$ is the full loss. Indeed $`Z_j\le2n_j(s_j-s_{j+1})`$, and the successive increments of $`\ln(1/s_j)`$ lie in $[0,\ln2]$. Sum by comparison with the integral of $x^{-1/2}$. Consequently the same error control holds over any collection of indices carrying a fixed positive proportion of the accumulated logarithmic drop. This is a relative estimate on the divergent scale. Bounding the total normalized losses uniformly remains open.
