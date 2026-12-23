# The determinant loss on passing to an additive image

A small loss in the count of an alphabet bounds the decrease of an entire interval of lattice minima. The stronger conclusion controls how many new independent directions the minimizing lattice of the coarser reading can use. The two readings may even have the same binary partition and very different sets of integer relations.

## A relative estimate

Let $F$ be any nonconstant monic integral polynomial with unit constant coefficient. In $n$ positions let $`\Lambda_F`$ be the lattice of fitting multiples of $F$. Write $S$ for the log number of distinct binary remainders, $s=S/n$, $\ell=\ln(1/s)$ and $u=\ln\sqrt2$. Suppose $s$ is sufficiently small. At any lattice $\Lambda\subseteq\mathbb Z^n$ put

~~~math
  B_t(\Lambda)=\min_{R\subseteq\Lambda}
         \big(\ln\det R+t(n-\mathrm{rank}\,R)\big),
      \qquad S_j(\Lambda)=\ln\#\big(\{0,\ldots,j\}^n\bmod\Lambda\big).
~~~

Use Euclidean covolumes, determinant one at rank zero and greatest-rank minimizers $`M_t(\Lambda)`$. Put $`M=M_u(\Lambda_F)`$, let $G$ be its primitive polynomial gcd with positive leading coefficient and set

~~~math
      k=n-\mathrm{rank}\,M,\qquad X=S-nH_G,\qquad H_G=\ln M(G),
~~~

where $M(G)$ denotes Mahler measure. We have $`0<X`$ and $k\ll X$ by the [early lattice estimate](a-growing-lattice-penalty-paid-by-every-ordinary-binary-count.md#the-early-lattice-and-the-error-scale).

**Theorem.** Uniformly for $`M\subseteq\Lambda_1\subseteq\Lambda_2\subseteq\mathbb Z^n`$, integers $j\ge1$, and $u\le t\le\ln j+\ell/4$, let $r$ be the rank of the image of $`M_t(\Lambda_2)`$ in $`\mathbb Z^n/\Lambda_1`$. Then

~~~math
 \boxed{\displaystyle
    B_t(\Lambda_1)-B_t(\Lambda_2)+\frac{\ell}{12}\,r
           \le S_j(\Lambda_1)-S_j(\Lambda_2)+O(s^{1/48}X).}           \tag{1}
~~~

Both terms on the left are nonnegative. The coefficient $1/12$ can be increased by changing the Gaussian scale. We give a proof at this value.

For an application take $P$ minimizing the ordinary binary count among the minimal polynomials of nontorsion units. Let $F$ be the primitive gcd of **all differences between distinct binary words with the same reading at $P$**, with positive leading coefficient. If $`X_P`$ is the fitted excess at $P$ defined as above, then for some absolute $\rho>0$,

~~~math
               (\deg F)\,\ell\ll s^\rho X_P .                       \tag{2}
~~~

In particular this bound includes all repeated and cyclotomic factors. The [application below](#the-full-gcd-of-the-binary-differences) gives the associated summable error for the three-position test. A [shortening argument](the-rank-of-all-linear-readings-of-the-binary-partition.md) extends (2) to all rational linear forms determined by the binary reading.

## Many distinct translates in a small cube

Let $E$ be orthogonal projection off $M$ in $k$ orthonormal coordinates, $K=E[-1/2,1/2]^n$ and $`J_i=E\Lambda_i`$. The [single cube formula (1)](one-volume-formula-for-all-images-of-an-ordinary-binary-word.md#a-single-projected-cube) gives

~~~math
   S_j(\Lambda_1)-S_j(\Lambda_2)=
         \ln\frac{V_{J_1}(jK)}{V_{J_2}(jK)}+O(s^{1/48}X),             \tag{3}
~~~

where $`V_J`$ is volume of the image modulo $J$. The lattice $M$ is saturated in $\mathbb Z^n$, so the integer kernel of $E$ is $M$. By [nesting](../2026-12-18/exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md#the-minimizing-spans) both optimizers at $t$ contain $M$. Indeed $M$ is still the greatest-rank optimizer at price $u$ inside $M$ itself. Use this as the smaller lattice for both inclusions. Define

~~~math
  g_t(J)=\max_{D\subseteq J}(t\,\mathrm{rank}\,D-\ln\det D).
~~~

Then $`B_t(\Lambda_i)=\ln\det M+kt-g_t(J_i)`$ by taking preimages. The lattice $`U=E M_t(\Lambda_2)`$ realizes $`g_t(J_2)`$. Put $`U_0=U\cap J_1`$ and $`h=\mathrm{rank}\,U`$. Thus $`U_0`$ has rank $h-r$, allowing $`U/U_0`$ to have torsion.

Take $\epsilon=s^{1/24}$ and $\sigma=j s^{-1/3}$. Let $A$ be the number of distinct classes of $U\cap\epsilon jK$ modulo $`U_0`$. Choose measurable representatives in $jK$ of its image modulo $`J_2`$ and translate those representatives by one point from each of the $A$ classes. The resulting sets are disjoint modulo $`J_1`$, up to boundaries. Indeed equality there first implies equality of the representatives modulo $`J_2`$, hence equality of the representatives themselves, forcing the two translating points to agree modulo $`U_0`$. Therefore

~~~math
       A V_{J_2}(jK)\le V_{J_1}((1+\epsilon)jK)
                            \le(1+\epsilon)^k V_{J_1}(jK).            \tag{4}
~~~

The last step uses the dilation inequality in the single cube formula. We will prove

~~~math
     \ln A\ge g_t(J_2)-g_t(J_1)+r\ln(\sqrt{2\pi}\sigma e^{-t})
                                      -O(sk).                         \tag{5}
~~~

Since $\ln\sigma-t\ge\ell/12$ and $\epsilon k\ll s^{1/48}X$, equations (3)–(5) prove (1).

## A Gaussian restricted to the small cube

Work in the span of $U$, treating $h=0$ trivially. With $`\Theta_D(\sigma)=\sum_{x\in D}\exp(-\|x\|^2/(2\sigma^2))`$, we have

~~~math
     A\,\Theta_{U_0}(\sigma)\ \ge
          \ \sum_{x\in U\cap\epsilon jK}\exp(-\|x\|^2/(2\sigma^2))
          \ \ge\ \frac{(\sqrt{2\pi}\sigma)^h}{\det U}\exp(-O(sk)).
                                                                        \tag{6}
~~~

The first inequality follows from the centered bound for a translated lattice Gaussian, by projection onto the span of $`U_0`$ followed by Poisson summation.

For the second inequality take the centered normal probability density of covariance $`\sigma^2 I_h/2`$, restricted without renormalizing to $(\epsilon j/2)K$ in the span of $U$. Denote it by $f$. Its integral is at least $\exp(-O(sk))$. Indeed if $y$ is the unrestricted Gaussian in this span it suffices that $`\|E^{\mathsf T}y\|_\infty\le\epsilon j/4`$. The [small-cell strip bound](one-volume-formula-for-all-images-of-an-ordinary-binary-word.md#the-upper-bound-by-small-cells) applies with column lengths squared $`p_i=\|Ee_i\|^2\le512s`$, $`\sum p_i=k`$. Passing to a subspace only reduces the variances. The negative log probability is at most

~~~math
     C\sum_{p_i>0}\exp(-c\epsilon^2j^2/(\sigma^2p_i))
         \ll (k/s)\exp(-c' s^{-1/4})\ll sk .
~~~

The autocorrelation $`f*\widetilde f`$, where $\widetilde f(y)=f(-y)$, is supported in $\epsilon jK$ and bounded by the unrestricted Gaussian density of covariance $`\sigma^2 I_h`$. Its sum over $U$ is the integral of the square of the periodization of $f$ over a fundamental domain. Cauchy–Schwarz bounds this below by $(\int f)^2/\det U$. Multiplying by $(\sqrt{2\pi}\sigma)^h$ proves (6). This argument transfers a continuous strip estimate to the lattice without assuming any correlation inequality for a discrete Gaussian.

## Bounding the mass in one class

Set $a=t+\tfrac34(\ln\sigma-t)$ and choose the greatest-rank optimizer $V$ in $`g_a(U_0)`$, of rank $l$. It is primitive in $`U_0`$. For the orthogonal quotient $`W=U_0/V`$, both $e^{-a}W$ and $e^a V^\vee$ are weakly stable, meaning that all sublattices have determinant at least one. These are the [two optimality tests](a-growing-lattice-penalty-paid-by-every-ordinary-binary-count.md#raising-the-last-threshold), obtained by adjoining lifts to $V$ or removing directions from it.

The [Gaussian bounds (2)–(3)](../2026-12-18/the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md#a-gaussian-bound-relative-to-the-integer-lattice) and Poisson summation give

~~~math
 \begin{aligned}
     \Theta_{U_0}(\sigma)&\le\Theta_V(\sigma)\Theta_W(\sigma),
     \\ \Theta_V(\sigma)&\le
       \frac{(\sqrt{2\pi}\sigma)^l}{\det V}
           \exp\big(O(k\exp(-c\sigma^2e^{-2a}))\big),
     \\ \Theta_W(\sigma)&\le
                    (C\sigma^2e^{-2a})^{h-r-l}.
 \end{aligned}
~~~

Indeed the scale in the dual Gaussian for $e^a V^\vee$ is $e^a/(2\pi\sigma)$, and the scale on $e^{-a}W$ is $\sigma e^{-a}\ge1$. By the choice of $a$, $\sigma^2 e^{-2a}=(\sigma e^{-t})^{1/2}$ tends to infinity at least as fast as $s^{-1/24}$. Hence the log error is $O(sk)$ and $C\sigma^2e^{-2a}\le\sqrt{2\pi}\sigma e^{-t}$. Since $`V\subseteq J_1`$ we have $`tl-\ln\det V\le g_t(J_1)`$. Combining,

~~~math
       \ln\Theta_{U_0}(\sigma)
          \le (h-r)\ln(\sqrt{2\pi}\sigma e^{-t})+g_t(J_1)+O(sk).
~~~

Substitute in (6) and use $`th-\ln\det U=g_t(J_2)`$. This gives (5).

## The full gcd of the binary differences

Take $P,F$ as in (2). A binary collision exists at small $s$. Moving a collision to both endpoints shows that $F$ is monic with unit constant term. Since $P\mid F$ and $F$ divides every binary difference in the kernel, the binary partitions agree. Use subscripts $F,P$ for their respective fitted parameters at $u$. By nesting $`M_F\subseteq M_P`$ and $`G_P\mid G_F`$, so $`0<X_F\le X_P`$.

Apply (1) with $`\Lambda_1=\Lambda_F`$, $`\Lambda_2=\Lambda_P`$ and $t=\ell/4$. At $u$ we have $`B_u(\Lambda_P)\le B_u(\Lambda_F)`$. Thus

~~~math
 \begin{aligned}
      (t-u)\deg F
         &\le B_t(\Lambda_F)-B_u(\Lambda_F)
         \\ &\le B_t(\Lambda_P)-B_u(\Lambda_P)+O(s^{1/48}X_F)
         \\ &\le (t-u)k_P+O(s^{1/48}X_P).
 \end{aligned}                                                       \tag{7}
~~~

The first line uses codimension at least $\deg F$ at every price. The [ordinary codimension bound (4)](a-summable-doubling-bound-at-every-ordinary-minimum.md#from-an-ordinary-minimizer-to-a-polynomial) proves (2), decreasing $\rho$ so that $\rho\le1/48$.

In the [three-position test (3)](three-position-relations-on-the-binary-partition.md#how-much-is-lost), the original error was bounded by a multiple of $`(S-nH_F)/\ell`$. The [trinomial estimate (1)](a-trinomial-at-comparable-length.md#a-test-on-the-original-words) and (2) now give the absolute error bound

~~~math
    \big|\ln(D_n/C_i)-(S-nH_F)\big|
             \ll s^\rho X_P\ll n s^\rho (r(n)-r(2n)).                 \tag{8}
~~~

Here $r(n)$ is the least binary log count per position over nontorsion algebraic units, equal to $s$ at the chosen width. By [summation over disjoint intervals](a-summable-doubling-bound-at-every-ordinary-minimum.md#the-summation-and-its-limit), after division by $S$ the error is absolutely summable over small-rate dyadic indices, even weighted by $s^{-\eta}$ for $`0\le\eta<\rho`$. This leaves the main term $`1-H_F/s`$ to control.
