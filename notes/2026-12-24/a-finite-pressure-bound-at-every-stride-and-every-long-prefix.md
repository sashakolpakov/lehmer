# A finite pressure bound at every stride and every long prefix

## What a large population of sparse returns would force

Take $x$ of order at least $n$ modulo an odd prime $p>2^{n-1}$. Let $d$ be the greatest number of positions in $[0,n)$ on which the powers have distinct binary subset sums, and write $\delta=d/n$. Define

~~~math
    Z_n(z)=\sum_{\substack{b\in\{0,1,-1\}^n
                       \\ \sum_i b_i x^i=0\bmod p}} z^{|\mathop{\mathrm{supp}}b|}.
~~~

For any $y\ne0$ write $`\Lambda_m(y)`$ for the integer relations on its first $m$ powers and set

~~~math
 B_m(y)=\min_{M\subseteq\Lambda_m(y)}
           \big(\ln\det M+9(m-\mathop{\mathrm{rank}} M)\big),
 \qquad a_m(y)=B_m(y)-B_{m-1}(y).
~~~

Use Euclidean covolumes of sublattices and $`B_0=0`$. The $`a_m`$ are nonnegative and nonincreasing by [submodularity on translates](../2026-12-18/exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md#the-minimizing-spans).

**Theorem.** For absolute constants $C,c>0$, simultaneously for all positive integers $r,m$ with $m\ge C d$, $rm\le n$ and all $`0<\lambda\le1`$,

~~~math
  \boxed{\displaystyle
  \frac{\ln Z_n(\lambda\delta/2)}{\lambda^2d}
       \ll \frac dm+
           \frac1\lambda\exp\left(-\frac{c m a_m(x^r)}{\lambda d}\right).}    \tag{1}
~~~

The [translated rank estimate (3)](../2026-12-09/how-closely-one-algebraic-source-matches-the-doubling-deficit-at-every-sampling-density.md#counting-two-kinds-of-support-loss) gives an absolute constant on the right. Here the ratio tends to zero if $\lambda\to0$ and at even one stride and length we have

~~~math
              m/d\to\infty,\qquad
               \frac{m a_m(x^r)}{\lambda d\ln(1/\lambda)}\to\infty .
~~~

In particular, a ratio at least $\epsilon>0$ forces

~~~math
      \boxed{\displaystyle
               m a_m(x^r)\ll_\epsilon
                   \lambda\ln(\mathrm e/\lambda)d
       \qquad(m\ge C_\epsilon d,\ rm\le n).}                          \tag{2}
~~~

The same conclusion follows if one only counts balanced returns or counts their supports once with the same activity. At the original bit length, [the unconditional bound (8)](#the-bound-at-the-original-length) gives a vanishing ratio whenever $\lambda\ln(2n)\to0$ and $\delta$ is sufficiently small. It also gives a [bound on the second moment of the roots (9)](#the-second-moment-of-the-reciprocal-roots).

Let $S$ be the log number of distinct binary sums on the original list. Summing (2) on the unstrided list also gives

~~~math
           S\ll_\epsilon d\left(1+
                     \lambda\ln(\mathrm e/\lambda)\ln(n/d)\right).      \tag{3}
~~~

Indeed $`S\le 2B_n(x)`$ by [binary comparison (1)](../2026-12-18/the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md) and the cost through $`\min(n,\lceil C_\epsilon d\rceil)`$ is $`O_\epsilon(d)`$ by the zero trial. Neither a universal improvement over the quadratic bound nor a positive uniform lower bound for $\delta$ is established here.

## A derivative estimate for one finite word

Work temporarily with a list $1,y,\ldots,y^{w-1}$ with order greater than $2(w-1)$. Put $`B=B_w(y)<\ln p`$ and let $M$ be a greatest-rank optimizer. Write $\Pi$ for projection off its real span and suppose $`b=\|\Pi e_0\|^2>0`$. Assume also that shifting a row of $M$ left by deleting initial zero entries and padding on the right with zeros keeps it in $M$. We verify this condition at the chosen width below. Let

~~~math
     f(t)=\ln\mathbb E_\chi
        \exp\left(t\sum_{j\lt w}\Re\chi(y^j)\right),
       \qquad Z(z)=\sum_{\xi\in\Lambda_w(y)\cap\{0,\pm1\}^w}
                         z^{|\mathop{\mathrm{supp}}\xi|}.
~~~

Here $\chi$ is a uniform additive character of the prime field. We claim

~~~math
        \boxed{\displaystyle
             \ln Z(t/2)\ll wt^3+\frac{t^2}{b} f'(2t)}
                       \qquad(0\lt t\le1/4).                            \tag{4}
~~~

The point is that the derivative uses exactly $w$ positions, even when bounding shifted labels in all suffixes.

The optimizer is saturated in $`\Lambda_w(y)`$ by minimality. It is also saturated in $\mathbb Z^w$, since any further index would be $p$ and would give $\ln\det M\ge\ln p$. Use the character torus of $\mathbb Z^w/M$, with labels denoted by their integer vectors. Write $`Z_M`$ for the signed sum restricted to $M$. We will use

~~~math
          0\le\ln Z(t/2)-\ln Z_M(t/2)\ll wt^3.                        \tag{5}
~~~

For clarity, this is the [projection comparison (3)](../2026-12-19/sparse-signed-counts-and-distinct-binary-sums-on-every-mask.md#transferring-the-signed-series) at price nine with the lifted label given by projection itself. Indeed $`e^{-9}\Pi\Lambda_w(y)`$ is weakly stable by adjoining lifts to $M$. Take ternary digits with probability $q=t/(1+t)$ of being nonzero and equiprobable signs. For $`\gamma\in\Pi\Lambda_w(y)`$ let $`p_\gamma`$ be the probability of a modular return with projection $\gamma$ and put $`A=\sum p_\gamma`$. Then $`p_\gamma\le p_0`$ by Fourier inversion on the torus with nonnegative factors. The conditional exponential moment estimate in the comparison gives $`p_\gamma\le A\exp(-\ln(1/q)\|\gamma\|^2/8)`$. Summing the geometric mean gives the same Gaussian sum as there, with

~~~math
       \ln(A/p_0)\le-2w\ln(1-q^{\,e^{18}/(32\pi\mathrm e)}).
~~~

This proves (5).

For a label $v$ let $`Q_j(v)`$ be the mean of $`\cos\theta_v`$ under the torus density proportional to

~~~math
        \exp\left(s\sum_{i=j+1}^{w-1}\cos\theta_{e_i}\right),
                           \qquad s=2t ,
~~~

where $`\theta_v`$ is the character angle. Write $Q(c)$ for the corresponding mean at $`c\in\mathbb F_p`$ under the full density defining $f(s)$. We have

~~~math
                  0\le Q_j(v)\le Q\left(\sum_{i\lt w}v_i y^i\right).
~~~

Indeed [monotonicity of cosine means](../2026-12-19/all-orders-decay-of-the-sparse-return-pressure.md#controlling-every-regular-character) permits adding the missing couplings and then arbitrarily large equal positive couplings on generators of $`\Lambda_w(y)/M`$. In the limit the torus characters are restricted to those factoring through the modular reading. Before the full density is applied, these added weights normalized to mass one converge to uniform measure on that finite subgroup. They concentrate there by compactness and are invariant under it.

Write $`I_k(s)`$ for the coefficient of $e^{\mathrm i k\theta}$ in $e^{s\cos\theta}$. These are nonnegative, $`I_1(s)\ge s/2`$, $`1\le I_0(s)\le e^s<2`$. The normalized Fourier series therefore dominates $1+t\cos\theta$ coefficient by coefficient. Integrate products on the torus and insert positions from right to left to obtain

~~~math
  \ln Z_M(t/2)\le
     \sum_{j=0}^{w-1}\sum_{k\ge1}
               \frac{2I_k(s)}{I_0(s)}Q_j(k e_j).
~~~

This uses $\ln(1+z)\le z$ for each normalized increment. The $k=2$ contribution is $O(s^2 f'(s))$ and the terms with $k\ge3$ cost $O(ws^3)$ by Taylor expansion. In fact, for every nonzero $c$ in the prime field,

~~~math
                    \sum_{j\lt w} Q(c y^j)\le f'(s) .                   \tag{6}
~~~

To see this, the cosine sums along $y^j$ and $c y^j$ have the same Haar law. The log integral of the exponential with respective couplings $s$ and $v\ge0$ is at most $f(s+v)$ by Hölder, with equality at $v=0$. Differentiate from the right there.

Set $`v_i=\langle e_i,\Pi e_0\rangle/b`$, so that $`v_0=1`$ and $`\sum_i v_i^2=1/b`$. In the suffix starting at $j$ use the functional $`e_{j+i}\mapsto v_i`$. It vanishes on all relations of that suffix in $M$ by the left shift condition. It therefore extends to a real additive functional on the quotient, by extending linearly from the image of the suffix in $`\mathbb R^w/\mathop{\mathrm{span}}M`$.

Integrating twice by parts along that direction as in the [second derivative inequality (6)](../2026-12-19/all-orders-decay-of-the-sparse-return-pressure.md#projection-identities-at-arbitrary-multiplicity) gives

~~~math
 Q_j(e_j)\le s\sum_{1\le i\lt w-j}v_i^2
 \left(Q_j(e_{j+i})+
       \tfrac12 Q_j(e_j+e_{j+i})+\tfrac12 Q_j(e_j-e_{j+i})\right).
~~~

Indeed the second derivative of the density divided by itself is a square minus $`s\sum_i v_i^2\cos\theta_{e_{j+i}}`$. The mean of the square equals the mean of the subtracted term. In the integral against $`-\cos\theta_{e_j}`$ use this mean as an upper bound on the contribution of the square and the cosine product identity for the other term.

Now sum over $j$ first for each fixed $i$. After passage to the prime field the three labels are $c y^j$ with $c=y^i,1+y^i,1-y^i$, all nonzero by the order condition. Each sum costs at most $f'(s)$ by positivity and (6). Consequently

~~~math
                  \sum_{j\lt w}Q_j(e_j)\le 2s f'(s)/b .
~~~

Since $`I_1(s)=O(s)`$, this proves (4) using (5).

## The small activity interval

We first obtain

~~~math
 \boxed{\displaystyle
             f(t)\ll wt^2+wt\exp(-c b/t) \qquad (t>0).}              \tag{7}
~~~

For $t\le1/4$ the pointwise bound $e^{t\cos\theta}\le e^{t^2}(1+t\cos\theta)$ gives

~~~math
                 f(t)\le C_0 wt^2+C_0(t^2/b)f'(2t)
~~~

by (4). To use the derivative at $t$ itself, repeat the coefficient comparison with a slightly shifted activity in $Z$. More precisely take $`t'=2 I_1(t)/I_0(t)`$. Then $t'=t+O(t^3)$ and $`0<t'<1/4`$ for all sufficiently small $t$. The bound $e^{t\cos\theta}\le e^{C t^2}(1+t'\cos\theta)$ still holds. Apply (5) at $t'$ and use $`e^{t\cos\theta}/I_0(t)`$ to dominate $1+t'\cos\theta$ in the torus calculation. All subsequent bounds there apply with $s=t$. We get

~~~math
              f(t)\le C_1 wt^2+C_1(t^2/b)f'(t) .
~~~

Subtract $`2C_1wt^2`$ to form $g(t)$. Taking a sufficiently small absolute $\kappa>0$ gives $`g(t)\le C_1(t^2/b)g'(t)`$ for $`0<t\le\kappa b`$. Thus $`g(t)\exp(b/(C_1 t))`$ is nondecreasing there. Use $f(\kappa b)\le w\kappa b$ and absorb $b/t$ into the exponential with a smaller constant. Above $\kappa b$ the bound $f(t)\le wt$ suffices. This proves (7). In particular (4), convexity $f'(2t)\le f(4t)/(2t)$ and $Z(t/2)\le e^{wt}$ give

~~~math
                \ln Z(t/2)\ll wt^3/b+wt\exp(-c' b/t).
~~~

## Selecting a width and transferring the estimate

Set $y=x^r$. Each of the first $m$ powers of $y$ occurs in the original word. Write $`k_l`$ for the codimension of a greatest-rank optimizer of $`B_l(y)`$. By the [binary Sauer bound](../2026-12-13/how-many-dissociated-subsets-a-passing-weighted-mask-contains.md#counting-one-binary-representative-per-sum) and binary comparison at price $u=\ln\sqrt2$,

~~~math
                 B_m(y)\le (9/u)48d\ln(\mathrm e m/d).
~~~

Take $C$ in (1) large enough that this is less than $m/100$ and $\ln p$. By [the shift inclusions](../2026-12-18/exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md#the-minimizing-spans) the codimensions are nonincreasing once the optimizer is nonzero. In $[m/4-1,m/3]$ the optimizers are nonzero and $`k_l\le m/900`$. Thus some integer $w\in[m/4,m/3]$ has $`k_{w-1}=k_w`$. The order of $y$ is at least $m>2(w-1)$.

In width $w$ the optimizer $M$ contains both paddings of the width $w-1$ optimizer. Its intersection with the first-coordinate hyperplane equals the latter shifted by one position, since the ranks agree and the latter is saturated. Here the first coordinate is active by uniqueness of the greatest-rank optimizer and translation toward an unused endpoint. This proves the required left shift condition by iteration. Let $h$ be the positive generator of the first coordinate image of $M$. Orthogonal projection in its span gives

~~~math
               a_w(y)=\ln h-\tfrac12\ln(1-b).
~~~

Indeed the length in the quotient by the first-coordinate kernel is the generator divided by the norm of the projection of $`e_0`$ onto the span. Since $`a_m(y)\le a_w(y)\le B_m(y)/w<\ln2`$, we have $h=1$ and $`b=1-e^{-2a_w(y)}\gg a_m(y)`$. If $`a_m(y)=0`$, (1) follows from $`Z_n(\lambda\delta/2)\le\exp(\lambda d)`$. Otherwise (7) applies.

Finally partition the positions into consecutive blocks of length at most $w$ in each residue class modulo $r$. The number $J$ of blocks is at most $n/w+r\ll n/m$. For $t=\lambda\delta\le1$ the exponential integral over the whole word dominates $`Z_n(t/2)`$ coefficientwise in the Fourier expansion. Hölder with exponent $J$ bounds its logarithm by $f(Jt)$ for the word of width $w$ at $y$. Each block starts at a nonzero scalar multiple of that list and missing entries may be restored by Fourier positivity. Equation (7) now gives

~~~math
       \ln Z_n(t/2)\ll (nt)^2/m + nt\exp(-c m a_m(y)/(nt)).
~~~

This proves (1).

## The bound at the original length

There is an unconditional improvement at the small end of the activity range. Take $`n=\lceil\log_2 p\rceil`$ and suppose $\delta$ is sufficiently small. There is a number $b\in(0,1]$ such that

~~~math
   b\gg\frac{S}{n\ln(2n)},\qquad
   \boxed{\displaystyle
      \ln Z_n(t/2)\ll n\left(\frac{t^3}{b}
                     +\frac{b^2}{\delta}\exp(-c b/t)\right)}
                                      \qquad (0\lt t\le b).              \tag{8}
~~~

Consequently the ratio in (1) tends to zero whenever

~~~math
                    \lambda d\ln(2n)/S\to0.
~~~

It suffices that $\lambda\ln(2n)\to0$, since $S\ge d\ln2$. To see this put $t=\lambda\delta$. The ratio is $O(\delta t/b+(b/t)^2 e^{-c b/t})$ and $t/b\to0$ under the displayed hypothesis.

Here is the proof. By the Sauer bound $S/n$ is small. The [exact lift (2)–(4)](../2026-12-18/exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md) applies since its parameter at price $u$ is at most $48S/n$, and hence its maximal price tends to infinity with $1/\delta$. It supplies a nontorsion algebraic unit with monic minimal polynomial $P$ reducing to zero at $x$. The price nine optimizer at width $n$ lies in the lattice $`M_P`$ of fitting multiples of $P$, and every modular relation of norm at most two lifts. In particular

~~~math
                 1\pm x^i\ne0\qquad(1\le i\lt n),
~~~

since no nonzero power of the unit is $1$ or $-1$. The order assumption in the derivative proof can be replaced by this condition, as only the nonzero scalars in (6) are needed.

Use $`M_P`$ for the character torus in the derivative estimate. This lattice is saturated and closed under deleting initial zeros. Inequality (5) remains valid since the signed sum over $`M_P`$ lies between the sums over the price nine optimizer and the modular kernel. All later steps therefore apply with $w=n$ and $b$ the squared endpoint projection off $`M_P`$.

Write $D=\deg P$ and $H=\ln M(P)$. We have $`D<n`$, $H\le1$ by the lift. Let $`V_l`$ have as columns the remainders of the first $l$ powers modulo $P$ in the power basis and set $`L_l=\frac12\ln\det(V_lV_l^{\mathsf T})`$ for $l\ge D$. The [endpoint and doubled block calculation](../2026-12-22/the-endpoint-leverage-and-angular-clusters-at-half-density.md#radial-costs-in-the-second-block) gives

~~~math
           b=1-e^{-2(L_n-L_{n-1})},\qquad
           L_n-L_{n-1}\ge\max\{H,D\ln2/(2n)\}.
~~~

In detail, deleting the first column gives the endpoint formula by the determinant lemma since multiplication by the unit has determinant of modulus one. The endpoint projection decreases with length by restriction of row vectors, so the increment is at least $`(L_{2n}-L_n)/n`$. In coordinates with the initial covariance equal to the identity, adjoining the next $n$ columns adds the covariance $`UU^*`$ for a matrix $U$ similar to multiplication by the $`n`$th power of the unit. Triangularize unitarily and retain the principal minors in Cauchy–Binet. This gives $`2(L_{2n}-L_n)\ge\sum_{P(z)=0}\ln(1+|z|^{2n})`$, at least both $2nH$ and $D\ln2$.

Hence $b\gg H+D/n$. Since $P$ is squarefree, [Vandermonde and packing (4)–(5)](../2026-12-23/joint-readings-and-fixed-powers-at-the-leading-rate.md#covolumes-and-circle-densities) give $S\le nH+O(D\ln(2n))$ by counting all binary remainders before reduction. This proves the lower bound on $b$.

In integrating the differential inequality for (7) we now have the sharper starting value

~~~math
                      f(\kappa b)\ll n b^2/\delta .
~~~

Indeed $f(v)\ll nv^2/\delta$ for all positive $v$ by the [translated independent positions argument](the-rank-from-the-roots-of-the-signable-set-polynomial.md#two-estimates-on-the-positive-ray). For $v\le\delta/4$ apply its exponential Hölder estimate directly, and above that range use $f(v)\le nv$. Thus the same integrating factor gives

~~~math
                f(t)\ll nt^2+(n b^2/\delta)e^{-c b/t}
~~~

for $t\le\kappa b$, and by the same quadratic estimate for $t\le 4b$ with larger constants. For $`0<t\le\min(b,1/4)`$ use (4) and $f'(2t)\le f(4t)/(2t)$ to obtain (8). For $`1/4<t\le b`$ the bound $nt$ suffices.

## The second moment of the reciprocal roots

Keep the assumptions of (8). For the [polynomials counting balanced signings](the-rank-from-the-roots-of-the-signable-set-polynomial.md#including-the-number-of-splittings) let $`\xi_{h,i}`$ be the $n$ roots of $`Q_h`$ with multiplicity, including zeros. Thus $`Q_h(z)=z^n F_h(1/z)`$ where the coefficient of $v^j$ in $`F_h(v)`$ sums $`w_I^h`$ over $j$-sets. Here $`w_I`$ is the fraction of signings with zero sum of signs and zero signed sum of powers, with $0^0=0$. For every real $h\ge0$ we have

~~~math
          \boxed{\displaystyle
       \frac1n\sum_i|\xi_{h,i}|^2
           \ll\frac{1+\ln^+(\delta/b)}{\delta}
           \ll\frac{\ln\ln(3n)}{\delta}.}                            \tag{9}
~~~

The constants are independent of $h$. The [annular lower bound (2)](the-rank-from-the-roots-of-the-signable-set-polynomial.md#counting-each-support-once) gives a lower bound of order $1/\delta$ for each fixed $h$ as $\delta\to0$.

Indeed $`F_h(v)`$ is dominated coefficientwise by $`Z_n(v)`$. By Jensen's circle formula and nonnegative coefficients,

~~~math
         \sum_i\ln^+(v|\xi_{h,i}|)\le\ln Z_n(v).
~~~

Integrate against $v^{-3}dv$ over the positive ray. The left side integrates to $`\tfrac14\sum_i|\xi_{h,i}|^2`$. Through $\min(b,\delta)/2$ apply (8), costing $O(n/\delta)$ since

~~~math
           \int_0^{b/2}e^{-c b/(2v)}\,\frac{dv}{v^3}
                       \ll b^{-2}.
~~~

Up to $\delta/2$ the [translated rank estimate](../2026-12-09/how-closely-one-algebraic-source-matches-the-doubling-deficit-at-every-sampling-density.md#counting-two-kinds-of-support-loss) costs $O((n/\delta)\ln^+(\delta/b))$. Above $\delta/2$ integrate $`\ln Z_n(v)\le 2nv`$. This proves (9) by $b\gg\delta/\ln(2n)$.

At large radii the same proof gives a direct tail estimate. For $R\ge4/b$, writing $`N_h(R)`$ for the number of roots of modulus at least $R$,

~~~math
      \frac{N_h(R)}n
                  \ll \frac1{bR^3}+\frac{b^2}{\delta}e^{-c' bR}.
~~~

Simply take $v=2/R$ in Jensen's inequality and use (8).
