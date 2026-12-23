# Near-full volume for binary readings of a stable recurrence

We compare the **number** of binary readings with the volume obtained by allowing all real digits between zero and one. The bound is uniform at finite widths. The log error is sublinear in the degree. We use a Gaussian upper bound for individual atoms, an exponential tilt chosen separately for each output and a choice of bit probabilities that makes the entropy costs cancel.

## Hypotheses and statement

Take a monic integral polynomial $Q$ of degree $D$ with constant term $\pm1$. Let $`v_i\in\mathbb Z^D`$ be the column of $X^i\bmod Q$ in the power basis, starting at $i=0$. For a width $j\ge D$ put

~~~math
   G_j=\sum_{0\le i\lt j}v_i v_i^{\mathsf T},\qquad
   T_j=\{a\in\mathbb Z^j:\sum_{i\lt j} a_i v_i=0\}.
~~~

Write $`\det T_j`$ for its covolume in its span. It equals $`\sqrt{\det G_j}`$ by the [complementary Gram identity](../2026-12-21/a-shorter-width-for-comparison-with-the-full-zonotope.md#determinants-and-a-multiple-near-the-required-length). Every interval of $j$ consecutive columns gives the same two determinants, since translation is unimodular on the quotient.

Let $D\to\infty$, $l=\ln\ln D$. Suppose $`D<m<n`$ with $n/m\ge l^7$ and $n\le D(\ln D)^{20}$. Suppose for $\lambda\le 2l^{-10}$ that

* every sublattice of rank $j$ in the dual of $`T_m`$ in its span has determinant at least $e^{-\lambda j}$,
* $`\ln(\det T_{m+1}/\det T_m)\le\lambda`$.

These are the two conditions of the [Gaussian slice estimate](../2026-12-21/a-gaussian-upper-bound-on-each-slice-of-the-collision-integral.md#the-error-after-normalizing-on-each-interval). The [stable recurrence construction](a-stable-recurrence-with-few-extra-roots.md) provides them for multiples of the small-measure polynomials we need. No restriction on multiplicities is required here.

Use ordinary Euclidean volume, so the integer lattice has covolume one. Put

~~~math
             B=\sum_{i\lt n}\{0,v_i\},\qquad Z=\sum_{i\lt n}[0,v_i].
~~~

**Theorem.** With absolute error bounds and for every positive integer $j$,

~~~math
  \boxed{\displaystyle
         \ln |jB|=\ln\mathop{\mathrm{vol}}(Z)+D\ln j+O(D/l).}            \tag{1}
~~~

Here $jB$ denotes a sum of $j$ copies. The lower bound for $B$ will be the main step.

## The largest atom for varying bit probabilities

Write $`G=G_n`$, $\eta=1/l$ and $s=\eta(1-\eta)$. Suppose the bits $`B_i`$ are independent with arbitrary probabilities $`p_i`$ satisfying $`p_i(1-p_i)\ge s e^{-\eta}`$. We claim that

~~~math
    \ln\max_w\Pr\left(\sum_{i\lt n} v_i B_i=w\right)
                    \le -\tfrac12\ln\det(2\pi sG)+O(D/l).            \tag{2}
~~~

For a turn $t\in\mathbb R/\mathbb Z$ let $`u=\|t\|`$ be its distance from zero. Put $f(t)=\min(u^2,\eta)$. The absolute value of the bit characteristic function is bounded by

~~~math
        (1-4p_i(1-p_i)\sin^2(\pi t))^{1/2}
          \le\exp(-2s e^{-\eta}\sin^2(\pi t))
          \le\exp(-b_0 f(t)), \qquad
        b_0=2s e^{-\eta}\frac{\sin^2(\pi\sqrt\eta)}{\eta}.
~~~

The last inequality uses monotonicity of the sine up to $\pi/2$ and of $\sin x/x$ there. We work throughout at sufficiently large $D$. Thus $`b=(1-\eta)b_0=2\pi^2s(1+O(\eta))`$.

Choose an interval $I$ of length $m$ uniformly inside the $n$ positions and put $q=l^4$. At phases $`t_i=v_i^{\mathsf T}y`$ use the integral over Haar probability on the torus

~~~math
 Z_I=\int_{\mathbb T^D}\prod_{i\in I}
            \left(\sum_{k\in\mathbb Z} e^{-bq(t_i-k)^2}\right)
                \prod_{i\notin I} e^{-b f(t_i)}\,dy.
~~~

Fourier inversion bounds every atom by $`\mathbb E_I Z_I`$. Indeed the cost in the exponential before periodizing on $I$ is $`bq\|t_i\|^2`$ there, at most $`bq f(t_i)/(4\eta)`$. Since $\Pr(i\in I)\le 2m/n$, the expected cost at each site is at most $`b_0 f(t_i)`$. Now use Jensen and then include all integer translates.

For fixed $I$ start with the interval alone, adding neighboring sites to keep an interval. At each step let $G'$ be the Gram matrix of the included columns with weight $q$ on $I$ and one elsewhere. At the initial step Poisson summation, exactly as in the [normalized integral calculation](../2026-12-21/a-gaussian-upper-bound-on-each-slice-of-the-collision-integral.md#bounding-each-normalized-integral), gives integral

~~~math
       \frac{(\pi/b)^{D/2}}{\sqrt{\det G'}}
                   \sum_{z\in T_m^\vee}e^{-bq\|z\|^2}
          \le \frac{(\pi/b)^{D/2}}{\sqrt{\det G'}}
                         \exp(O(m e^{-c bq})).
~~~

For the inequality apply the [weakly stable Gaussian bound (2)](../2026-12-18/the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md#a-gaussian-bound-relative-to-the-integer-lattice) to $`e^\lambda T_m^\vee`$. Here $bq\gg l^3$.

At a new column $v$ write $u=v^{\mathsf T}(G')^{-1}v\le e^{2\lambda}-1$, by keeping just the $m$ nearest old columns with weight one and using the determinant lemma. The [one-dimensional comparison](../2026-12-20/a-truncated-gaussian-bound-for-each-new-phase-and-ordinary-binary-atoms.md#the-one-dimensional-comparison) bounds the factor by which the integral changes by

~~~math
    \frac{\int_{-1/2}^{1/2} e^{-bt^2/u-b f(t)}\,dt}
         {\int_{-1/2}^{1/2} e^{-bt^2/u}\,dt}
        \le (1+u)^{-1/2}+O(e^{-c b\eta/\lambda}).
~~~

Here are details for the clipped quadratic. Along velocity $(G')^{-1}v/u$ multiply the old integrand by $e^{bt^2/u}$, where $t$ is the new phase. For each choice of lifts on $I$, the product becomes a supremum of exponentials of convex quadratics. Indeed each other site can use an integer translate of its quadratic or the constant penalty $b\eta$. The added quadratic cancels the total negative curvature if all quadratic penalties are used, and suffices for any subset. Summation and integration over the zero fiber preserve convexity, and the resulting function is even. Thus the density ratio to $e^{-bt^2/u}$ increases in $`|t|`$ and the new factor decreases. This proves the comparison. Replacing $f(t)$ by $t^2$ inside the integral costs only the Gaussian tail outside $\sqrt\eta$, and extension of the Gaussian integrals to the real line gives the displayed estimate.

The main terms telescope by the determinant lemma, with final $G'\succeq G$. Since $b\eta/\lambda\gg l^8$, both exponential errors cost $o(D/l)$ in total in the logarithm. Finally $(\pi/b)^{D/2}=(2\pi s)^{-D/2}\exp(O(D/l))$. This proves (2).

The same proof works for $j$ independent copies of every bit, with the same probability at each copy of a site. Multiply $`b_0,b`$ throughout by $j$ and replace $sG$ in (2) by $jsG$. The exponent in the initial Gaussian sum and the scaled cutoff in the one-dimensional comparison only increase. Thus the implied constant stays absolute.

## Entropy with most probabilities at the two extremes

Now let $`\eta\le p_i\le1-\eta`$ with at most $D$ exceptional positions at which $`p_i`$ lies strictly between these two values. Let $W$ be the random sum using $j$ copies, $x=\mathbb E W$ and $\Sigma=jsG$. We will show

~~~math
         \mathsf H(W)\ge \tfrac12\ln\det(2\pi\mathrm e\Sigma)
                                               -O(D/l).              \tag{3}
~~~

The extra factor $\mathrm e$ relative to (2) will cancel the same factor from a differential entropy. For an actual output $w$ put

~~~math
 z=\Sigma^{-1/2}(w-x),\qquad
 u_i=\Sigma^{-1/2}v_i,\qquad h_i=\langle u_i,z\rangle .
~~~

Here $`\sum_i u_i u_i^{\mathsf T}=I/(js)`$. Put $`b_i=v_i^{\mathsf T}G^{-1}v_i`$. Then $`\sum b_i=D`$ and $`b_i\le2\lambda`$, since $i$ is the endpoint of some interval of length $m+1$ and the corresponding value there is $`1-(\det T_m/\det T_{m+1})^2`$. Also $`\|u_i\|^2=b_i/(js)`$.

Tilt the independent bits by the linear functional $\langle\Sigma^{-1}(w-x),W-x\rangle$, adding $`h_i`$ to each log odds. At sites with $`|h_i|\le\eta`$ the new variance is at least $s e^{-\eta}$ since the log variance has derivative bounded by one in absolute value with respect to the log odds. At sites with $`|h_i|>\eta`$ the new variance is still at least $`s e^{-|h_i|}`$. In the atom bound (2) for $j$ copies, inserting the same majorant $`e^{-jb_0 f(t)}`$ at such a site costs at most
$`2js(e^{-\eta}-e^{-|h_i|})\le 2js|h_i|`$
in the log bound, by the sine estimate before clipping. Thus the total cost is $`O(j\eta^{-1}\sum |h_i|^3)`$ since $s\le\eta$ and $`|h_i|>\eta`$ there.

The centered log moment generating function of a Bernoulli variable at $`h_i`$ is $`\tfrac12p_i(1-p_i)h_i^2+O(|h_i|^3)`$, by the globally bounded third derivative. Undoing the tilt costs this log moment generating function summed over all copies, minus $`\|z\|^2`$. Since $`js\sum h_i^2=\|z\|^2`$, we obtain

~~~math
 \begin{aligned}
     \ln\Pr(W=w)\le{}&-\tfrac12\ln\det(2\pi\Sigma)
                     -\tfrac12\|z\|^2+O(D/l)
       \\ &+O\left(j\sum_{i\ {\rm exceptional}} h_i^2
                       +\frac j\eta\sum_i |h_i|^3\right).
 \end{aligned}                                                        \tag{4}
~~~

Average over $w=W$. The covariance of $z$ lies between $I$ and $I/(4s)$, so $`\mathbb E\|z\|^2\ge D`$ and $`j\sum_{\rm exceptional}\mathbb E h_i^2\ll D\lambda/s^2`$. Further, $`h_i`$ is a sum of independent centered bits with coefficients $`\langle u_i,u_a\rangle`$ over $j$ copies of each $a$. Their squared coefficients sum to $`\|u_i\|^2/s`$. The fourth moment is at most a constant times the square of this sum by expanding and using independence. Hence

~~~math
       \frac j\eta\sum_i \mathbb E|h_i|^3
          \ll \frac{\sum_i b_i^{3/2}}{\eta\sqrt j\,s^3}
          \ll\frac{D\sqrt\lambda}{\eta s^3}\ll D/l .
~~~

Taking expectations in (4) proves (3).

## Filling the volume in logarithmic size

Take $X$ uniform on the translate $`j\eta\sum_i v_i+j(1-2\eta)Z`$. For each $X=x$ choose a vertex of the nonempty compact polytope

~~~math
             j\sum_i p_i v_i=x,\qquad \eta\le p_i\le1-\eta.
~~~

At most $D$ coordinates are interior, since otherwise a linear dependence permits a two-sided perturbation. A measurable choice is obtained by listing the finitely many active constraint systems of full rank and taking the first feasible solution. Generate $W$ conditionally as above. In whitened coordinates the error satisfies

~~~math
      \mathbb E\big[\|\Sigma^{-1/2}(W-X)\|^2\mid X\big]
                   \le D+O(D\lambda/s)
~~~

since the exceptional positions have total $`b_i`$ at most $2D\lambda$. The Gaussian maximum entropy bound and conditioning give

~~~math
    \mathsf h(X\mid W)=\mathsf h(X-W\mid W)
          \le\mathsf h(X-W)
          \le \tfrac12\ln\det(2\pi\mathrm e\Sigma)+O(D\lambda/s).
~~~

Here $\mathsf h$ denotes differential entropy. The densities exist and have finite entropy since $X$ is uniform on a bounded body and $W$ has finite support. The mutual information identity and (3) give

~~~math
      \ln |jB|\ge\mathsf H(W)
          =\mathsf H(W\mid X)+\mathsf h(X)-\mathsf h(X\mid W)
          \ge\ln\mathop{\mathrm{vol}}(Z)+D\ln j-O(D/l).
~~~

For the other direction let $F$ be the centered parallelepiped spanned by $D$ consecutive columns. This is a fundamental cell up to boundaries. There is a choice with

~~~math
        \ln\frac{\mathop{\mathrm{vol}}(Z+tF)}{\mathop{\mathrm{vol}}(Z)}
                       \le 2tD^2/n \qquad(t\ge0).                    \tag{5}
~~~

Indeed the volume of a zonotope as a polynomial in its segment lengths is the sum of the absolute maximal minors times the corresponding products of lengths. Its nonnegative partial derivatives at all lengths one sum to $`D\mathop{\mathrm{vol}}(Z)`$ by homogeneity. A uniformly random consecutive block of length $D$ includes any site with probability at most $2D/n$, proving the derivative bound for the log volume for one block. The log volume is concave in $t$ by Brunn–Minkowski. Finally the disjoint cells up to boundaries at the points of $jB$ are contained in $jZ+F$. Use (5) with $t=1/j$ to prove (1).
