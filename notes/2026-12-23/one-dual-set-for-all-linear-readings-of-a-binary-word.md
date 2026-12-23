# One dual set for all linear readings of a binary word

## Simultaneous tests on additive frequencies

Take a [winning input](a-poisson-integral-of-the-multiplicative-spectrum-and-the-abel-sum.md#the-two-estimates) at a prime $p$ of $n^3$ bits. Its multiplier $x$ has order at least $n^3$. Write

~~~math
     A_v=\sum_{a=0}^{v-1}\{0,x^a\},\qquad A=A_n,\quad
     S_v=\ln|A_v|,\quad S=S_n,\quad s=S/n,\quad Z=2S-S_{2n}.
~~~

Use $n$ sufficiently large and $s$ sufficiently small. For some absolute $\delta>0$ put

~~~math
                            \epsilon=s^\delta Z.
~~~

As usual $jA$ means a sum of $j$ copies. For **every integer** $j\ge1$ we construct a set $`D_j\subseteq\mathbb F_p`$ of additive frequencies and a positive function $`W_j`$ on the same field. They depend on the winning word and $j$ alone.

Let $Y$ be an arbitrary $r$ by $m$ matrix over $`\mathbb F_p`$, with columns $`y_i`$. For $`\xi\in\mathbb F_p^r`$ use $`y_i\cdot\xi`$ for the ordinary field pairing. Put

~~~math
     S_j(Y)=\ln\left|Y(jA)^m\right|
           =\ln\left|\sum_i y_i(jA)\right|.
~~~

For either $`f=\mathbf1_{D_j}`$ or $`f=W_j`$ we have

~~~math
 \boxed{\displaystyle
    \ln\left(\frac1{p^r}\sum_{\xi\in\mathbb F_p^r}
                     \prod_{i=1}^m f(y_i\cdot\xi)\right)
           =-S_j(Y)+O(m\epsilon).}                                    \tag{1}
~~~

The same upper bound holds with arbitrary constants added to the individual forms, taking $\ln0=-\infty$. The constant is independent of the rank, coefficients, number of forms and alphabet. For $m=1$ and $Y=(1)$ this gives $`\ln|D_j|=\ln p-\ln|jA|+O(\epsilon)`$.

There is a width $w=n-O(\epsilon)$ and a monic integral recurrence $G$ of degree $k\ll\epsilon$ with unit constant term. An element $\xi$ belongs to $`D_j`$ exactly when the centered real phases $`t_i`$ representing $\xi x^i/p$ modulo one on $`0\le i<w`$ satisfy

~~~math
       G(\text{shift})t=0,\qquad
       \max_i|t_i|\le 1/(4j),\qquad
       \sum_i|t_i|\le k/j.                                           \tag{2}
~~~

Here the recurrence is an equality of real numbers at every fitting position. One consequence controls **every intervening shift** even when testing individually would cost too much in (1). For every $v\ge w$,

~~~math
 \boxed{\displaystyle
     \ln\left|\bigcap_{a=0}^{v-w} x^{-a}D_j\right|
          =\ln p-\ln|jA_v|+O((1+v/n)\epsilon).}                       \tag{3}
~~~

A second consequence gives a [positive function with positive additive transform](#the-two-positive-functions) whose nontrivial multiplicative spectrum satisfies the Poisson test.

## A fixed set of coordinates

Work at the [algebraic winner corresponding to the given prime input](a-supporting-line-at-every-ordinary-minimum.md#a-single-polynomial-and-its-quotient-volume). Use the last consecutive equality of ordinary optimizing codimensions before $n$ in the [proof of (4)–(5)](a-summable-doubling-bound-at-every-ordinary-minimum.md#from-an-ordinary-minimizer-to-a-polynomial), and the [bound on its degree in (5)](a-supporting-line-at-every-ordinary-minimum.md#a-single-polynomial-and-its-quotient-volume). In detail, at the earlier width $w$ the optimizer at price $\ln\sqrt2$ consists of all the fitting multiples of a monic unit polynomial $G$ of degree $k$, with

~~~math
     1\le k\ll s^\rho Z,\qquad n-w\le k+1,\qquad
               0\lt S_w-w\ln M(G)\ll Z                                \tag{4}
~~~

for some absolute $\rho>0$. Here $M(G)$ is Mahler measure. Indeed the excess at $n$ is $O(Z)$ by the native estimate there and the binary transfer through $2n$. The original gcd divides $G$ by nesting, $`S_w\le S`$, and the correction $(n-w)\ln M(G)$ is $O(k)$. Positivity at $w$ follows from the same native estimate there. All multiples of $G$ vanish at $x$.

Write $U$ for the $k$ by $w$ projection in [the common metric](one-metric-for-all-alphabets-and-all-images.md#the-common-metric), denoted there by $TE$. Its rows span the real recurrence space of $G$. Its nonzero columns have the form $`v_i=c_i u_i`$ where

~~~math
     \|u_i\|=1,\qquad 0\lt c_i\le1,\qquad
             \sum_i c_i u_i u_i^{\mathsf T}=I_k,\qquad \sum_i c_i=k .
~~~

Set $\Delta=U\mathbb Z^w$, a full lattice, and let $`\tau:\Delta\to\mathbb F_p`$ read the original coefficients at $x$. This is well defined, since the integer kernel of $U$ consists of the fitting multiples of $G$. It is onto since the first power is one.

Let $L\subseteq\Delta^m$ be the kernel of $`(b_i)\mapsto\sum_i y_i\tau(b_i)`$. It has index $`p^{\mathrm{rank}\,Y}`$. For a lattice $L$ of full rank $d=mk$ put

~~~math
   F_L(t)=\min_{\Gamma\subseteq L}
      \{\ln\det\Gamma+(d-\mathrm{rank}\,\Gamma)t\}.
~~~

Determinants mean covolumes on the respective spans. The [metric formula (6)](one-metric-for-all-alphabets-and-all-images.md#pulling-the-metric-back-to-integer-rows) gives

~~~math
      S_j(Y)=-m\ln\det\Delta+F_L(\ln j)+O(m\epsilon).                  \tag{5}
~~~

Indeed interleave $m$ words of length $w$, replacing the minimal polynomial $P$ of the unit by $P(T^m)$. Its relation lattice is a direct sum. The ordinary optimizer is the direct sum of $m$ copies of the one at $w$, by splitting any trial into its kernel and projection on successive channels, as in the [pair calculation](the-weighted-cost-of-two-modular-readings.md#applying-the-formula-for-all-images). Its gcd is $G(T^m)$ by interleaving, and the native log support and excess multiply by $m$. The common metric is the direct sum since the determinant factors and optimizing weights in a block sum to its dimension. Thus the error at $w$ is $O(m(k+s^{1/48}Z))$. Restoring the missing $n-w$ sites directly could cost $(n-w)\ln(j+1)$ per channel. Instead, $jA$ can be covered by $\exp(O(\epsilon))$ translates of $`2jA_w`$ as follows.

The scalar counts satisfy

~~~math
       \ln|jA|-\ln|jA_w|\ll \epsilon .                               \tag{6}
~~~

Indeed at each of $w,n$ the [weighted cost](a-submodular-formula-for-all-alphabets.md#a-weighted-determinant) at price $\ln\sqrt2+\ln j$ in the modular kernel is the scalar log count up to $O(\epsilon)$ as in the [proof of (9)](multiplicative-energy-and-rich-lines-at-every-prime.md#the-lift-for-an-arbitrary-alphabet). The ordinary optimizer for the algebraic reading is contained in the weighted optimizer for its modular quotient, by monotonicity of the weight correction, submodularity and nesting. Both codimensions are therefore at most $k$. The consecutive equality at $w,w+1$ supplies a scalar row in the algebraic kernel with last entry one and squared distance at most two to the span of the preceding optimizer padded with zero. Indeed the extra generator has residual length at most $\sqrt2$ by optimality at the ordinary price, so its nonzero integral last entry has modulus one. At each extension the old weighted optimizer contains the needed translate of the preceding lattice by nesting. Insert the translated row with new coordinate weight one as in that same proof. This costs $O(1)$ per site independently of $j$ and proves (6).

By (5) at width $w$ the log cost of doubling $j$ in each scalar copy is $O(\epsilon)$, since $`F_L`$ has slopes between zero and $k$ there. A maximal disjoint family of translates of $`jA_w`$ by members of $jA$ therefore has size $\exp(O(\epsilon))$ by (6). Their centers plus $`jA_w-jA_w`$, a translate of $`2jA_w`$, cover $jA$. Apply this in each channel and use the same doubling estimate for the joint output, now with slopes at most $mk$. This proves (5) at $n$.

## A Gaussian and a set with a phase bound

For $`\eta\in\mathbb F_p`$ define

~~~math
   \mathcal P_\eta=\{z\in\mathbb R^k:
             U^{\mathsf T}z\equiv\eta(1,x,\ldots,x^{w-1})/p
                                      \pmod{\mathbb Z^w}\},\qquad
   W_j(\eta)=\sum_{z\in\mathcal P_\eta}e^{-\pi j^2\|z\|^2}.
~~~

This is a nonempty coset of $\Delta^\vee$, since its defining character factors through $\Delta$ by $\tau$. For the set $`D_j`$ in (2), the condition is precisely that the coset have a member $z$ with

~~~math
          \|U^{\mathsf T}z\|_1\le k/j,\qquad
                       \|U^{\mathsf T}z\|_\infty\le1/(4j).
~~~

Let $`b=\mathrm{rank}\,Y`$. As $\xi$ varies, the products of the cosets at $`y_i\cdot\xi`$ partition $L^\vee$ with multiplicity $p^{r-b}$. Indeed their restrictions to $\Delta^m$ are precisely the characters of $\Delta^m/L$, each repeated this many times. Adding constants to the forms translates the entire lattice. Write $`\Theta(Q)=\sum_{u\in Q} e^{-\pi\|u\|^2}`$. The translated sum of Gaussians is at most the centered sum by Poisson summation. For the centered sum that formula gives

~~~math
     \Theta(jL^\vee)=j^{-d}\det L\cdot\Theta(j^{-1}L),\qquad
       \ln\Theta(j^{-1}L)=d\ln j-F_L(\ln j)+O(d).                    \tag{7}
~~~

For the second identity take a minimum determinant sublattice $J$ in $j^{-1}L$, allowing rank zero. Its determinant is $`\exp(F_L(\ln j)-d\ln j)`$. The dual of $J$ in its span and the projection of $j^{-1}L$ off that span both have all sublattice determinants at least one by the [optimality tests](a-growing-lattice-penalty-paid-by-every-ordinary-binary-count.md#raising-the-last-threshold). The [weakly stable Gaussian estimate (2)](../2026-12-18/the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md#a-gaussian-bound-relative-to-the-integer-lattice) bounds their theta sums by $\exp(O(d))$. Now $\Theta(J)=\Theta(J^\vee)/\det J$ is a lower bound. Summing on cosets of $J$ with the central bound gives the matching upper estimate. Since $\det L=p^b(\det\Delta)^m$, (5) and (7) prove (1) for $`W_j`$.

For the set upper bound, the body $`\{z:\|U^{\mathsf T}z\|_1\le k\}`$ contains the Euclidean ball of radius $\sqrt k$ by Cauchy–Schwarz, and has volume at most $\exp(O(k))$. Here is an elementary volume proof. For each basis of directions with indices $I$, let $`D_I`$ be its absolute determinant. Give it probability $`D_I^2\prod_{i\in I}c_i`$. These probabilities sum to one by Cauchy–Binet, and the marginal at $i$ is $`c_i`$, by varying its weight in the determinant of the identity. By convexity,

~~~math
 \int e^{-\|U^{\mathsf T}z\|_1}\,dz
     \le \mathbb E_I\int e^{-\sum_{i\in I}|\langle u_i,z\rangle|}\,dz
     =2^k\sum_I D_I\prod_{i\in I}c_i\le 2^k k^k/k!.
~~~

This proves the volume estimate. Packing balls of radius $\sqrt k/2$ inside a fixed dilate now covers the body by $\exp(O(k))$ translates of the radius-$`\sqrt k`$ ball. For the $m$ blocks after scaling by $j$ this yields $\exp(O(d))$ translates of a radius-$`\sqrt d`$ ball. Each contains at most $e^{\pi d}\Theta(jL^\vee)$ points of any translate of the scaled lattice. Using the coset multiplicity proves the set upper bound.

For the lower bound choose $`z=(z_1,\ldots,z_m)`$ in $jL^\vee$ with probability proportional to $`e^{-\pi\|z\|^2}`$. In each block round its coordinates to the nearest integers. Also round the coordinates of $`4U^{\mathsf T}z_i`$ to the nearest integers. The Shannon entropy of this entire record is $O(d)$. Indeed for $`\|a\|\le4`$ the nearest integer to $\langle a,z\rangle$ has entropy $`O(\|a\|)`$, uniformly in the lattice. Completing the square and using the centered bound gives

~~~math
   \Pr(|\langle a,z\rangle|\ge t)\le 2e^{-\pi t^2/\|a\|^2}
~~~

for nonzero $a$. The entropy estimate follows by summing $-u\ln u\ll\sqrt u$ over nonzero integer bins and bounding the zero bin by the probability outside it. Use subadditivity and $`\sum_i\|v_i\|=k`$.

Some record has probability at least $\exp(-O(d))$. Since each individual point has mass at most $1/\Theta(jL^\vee)$, this record has at least $\exp(-O(d))\Theta(jL^\vee)$ points. Subtract one fixed point in the record and divide by $j$. Each resulting block has norm at most $\sqrt k/j$, giving the required one-norm condition by Cauchy–Schwarz, and the second rounding gives the maximum phase condition. The records of frequency values of these differences are distinct, since two lifts with the same phases in $[-1/4,1/4]$ must agree by injectivity of $U^{\mathsf T}$. Restoring the factor $p^{r-b}$ proves the lower bound of (1).

## No loss per intervening delay

Suppose two windows of length $w$ starting $a\le w-k$ apart satisfy (2) at alphabet $2j$. The centered phases coincide on the overlap, and $k$ consecutive values determine a recurrence sequence in both directions. Every intermediate window therefore satisfies the recurrence. Its one-norm is at most the sum of the endpoint one-norms, so it satisfies (2) at $j$.

Choose starting sites from $0$ to $v-w$, including both ends, with spacing $\lfloor w/2\rfloor$ except possibly for the last step, which can be shorter. For $v=w$ use just zero. These $m=O(1+v/n)$ windows cover the entire interval with bounded multiplicity. Test the frequencies at just these starts, using (1) with the row of corresponding powers of $x$. At $j$ this bounds the full intersection from above, and at $2j$ it bounds it from below by the preceding paragraph. The associated digit counts, using width $w$ in (5), lie between $`|jA_v|`$ and $`|10jA_v|`$. Their logs differ by $O(m\epsilon)$. Indeed add extra copies of each length-$`w`$ summand until every site has at least $10j$ digits of capacity. At each such step a set $C+B$ with summand $B$ a scaled copy of $`jA_w`$ gains a factor at most $`|12B|/|B|`$ on adding $9B$. To see this, keep a maximal disjoint list of translates of $B$ by members of $C$. Their centers plus $B-B$ cover $C$, so adding $10B$ costs at most $`|12B|`$ per center. Now use the scalar form of (5) at $w$. This proves (3).

In particular for $0\le l\le n$ we have

~~~math
   \ln\frac{|\bigcap_{a=0}^l x^{-a}D_j|}{|D_j|}
       =S-S_{n+l}+O(\epsilon+k\ln j).                                \tag{8}
~~~

For binary counts, replacing $w+l$ by $n+l$ costs at most $(n-w)\ln 2$. For the alphabet cost use (5) on the bounded list of windows just chosen, with slopes at most $mk$. Thus the error in (8) remains a power saving in $s$ times $Z$ even for $j\le\exp(s^{-\delta/2})$.

## The two positive functions

Take $1\le j\le\exp(s^{-\delta/2})$, and write $\epsilon'=\epsilon+k\ln j$. Use normalized additive Fourier transform on $`\mathbb F_p`$, and consider

~~~math
    f_j(a)=\frac{\widehat W_j(a)}{\widehat W_j(0)}
          =\frac{\displaystyle\sum_{u\in\Delta:\tau(u)=a}
                                    e^{-\pi\|u\|^2/j^2}}
                  {\displaystyle\sum_{u\in\Delta:\tau(u)=0}
                                    e^{-\pi\|u\|^2/j^2}} .             \tag{9}
~~~

This follows by Poisson summation on each coset of $\Delta^\vee$. The function is strictly positive, even and at most one. On the multiplicative characters of $`\mathbb F_p^\times`$ assign zero weight to the principal character. Give the others probabilities proportional to

~~~math
               \left|\sum_{a\ne0} f_j(a)\chi(a)\right|^2 .
~~~

One gets the **same probability** $\nu$ on using $`W_j`$ instead. Indeed additive inversion gives the nonprincipal sums for $`W_j`$ by taking the conjugate sums for $`f_j`$ times $`\widehat W_j(0)`$ and a Gauss sum of modulus $\sqrt p$. The last modulus follows by expanding its square and summing the additive character at each fixed quotient of the two nonzero indices.

With $`g(y)=\ln|A+yA|-S`$, $`T(y)=\sum_\chi\nu(\chi)\chi(y)`$ and $`E=(p-1)\sum_\chi\nu(\chi)^2`$, we have

~~~math
 \boxed{\begin{aligned}
     \ln E&\ll \epsilon+\ln(2n),\qquad |T(y)|\le\exp(-g(y)+O(\epsilon')),
     \\ \ln T(x^l)&=S-S_{n+l}+O(\epsilon')
                                    \qquad(0\le l\le n/2).
 \end{aligned}}                                                       \tag{10}
~~~

Thus (8) and (10) describe the same log decay. The first requires one additive frequency to survive **simultaneously** through all intervening windows. The second is the correlation of a single multiplicative character probability computed from either side of an additive Fourier pair.

To see the pointwise assertions write

~~~math
   C(y)=\sum_{a\bmod p}f_j(a)f_j(ya),\qquad
   c_0=1+\frac1{p-1}\left(\sum_{a\ne0} f_j(a)\right)^2 .
~~~

Additive Parseval and (1) give

~~~math
   \ln C(y)=2\ln|jA|-\ln|jA+y(jA)|+O(\epsilon)
            =S-g(y)+O(\epsilon').
~~~

For the second equality use the alphabet slopes in (5). Also $`W_j(0)=\Theta(j\Delta^\vee)\le\exp(O(k))`$ since $U^{\mathsf T}$ embeds $\Delta^\vee$ in the integer lattice without increasing lengths. Its image projects injectively to some $k$ coordinates, so the theta sum is at most $\Theta(\mathbb Z^k)$. By (1), $`\sum_a f_j(a)=W_j(0)/\widehat W_j(0)\le\exp(S+O(\epsilon'))`$. Consequently $`c_0=1+o(1)`$ whereas $`C(1)=\exp(\ln|jA|+O(\epsilon))`$. The probability is defined, and multiplicative orthogonality gives

~~~math
                        T(y)=\frac{C(y)-c_0}{C(1)-c_0}.
~~~

This proves the upper bound since $g(y)\le S$. At $y=x^l$, $0\le l\le n/2$, the [short-shift comparison (7)](a-poisson-integral-of-the-multiplicative-spectrum-and-the-abel-sum.md#at-one-length) gives $`g(y)=S_{n+l}-S+O(\epsilon)`$, decreasing $\delta$ if necessary. Moreover a largest addition fiber has size at least $`|A_{n-l}|\ge e^{S/2}`$ by overlap and concatenation. Hence $g(y)\le S/2+O(\epsilon)$ by the [fiber bound (6)](multiplicative-energy-and-rich-lines-at-every-prime.md#the-cost-of-a-line). Thus $C(y)$ is exponentially large in $S$ and the subtraction does not change the log estimate.

## Bounding the whole multiplicative spectrum

For each real $R\ge1$ let

~~~math
     B_R=\{\tau(u):u\in\Delta,\ \|u\|\le Rj\sqrt k\}.
~~~

This contains $`jA_w`$ by the column representation of $U$. Write $`L_0=\ker\tau`$. The sum of $`e^{-\pi\|u\|^2/(Rj)^2}`$ on each coset contributing to $`B_R`$ is at least $`e^{-\pi k}\Theta((Rj)^{-1}L_0)`$ by pairing opposite lattice points around a short representative. Hence

~~~math
      |B_R|\le e^{\pi k}
             \frac{\Theta((Rj)^{-1}\Delta)}{\Theta((Rj)^{-1}L_0)}
             \le |jA|\exp(O(\epsilon+k\ln R)).
~~~

Indeed Poisson summation bounds the numerator by $(Rj)^k e^{O(k)}/\det\Delta$, and the denominator is at least $`\Theta(j^{-1}L_0)`$, evaluated in (7), (5). A maximal disjoint family of translates of $`jA_w`$ by members of $`B_R`$ fits in $`B_{R+1}`$ and therefore covers $`B_R`$ by $\exp(O(\epsilon+k\ln(2R)))$ translates of $`jA_w-jA_w`$ on taking differences, using (6).

For $`a\notin B_R`$, split the exponent in (9) in half. One half gives $e^{-\pi k R^2/2}$. The remaining sum is bounded by its centered value, at most $2^{k/2}$ times the original denominator by Poisson summation. Thus summing over $`B_1`$ and $`B_{R+1}\setminus B_R`$ for positive integers $R$, the function $`f_j`$ is pointwise dominated by a positive linear combination of translated indicators of $jA-jA$ with total coefficient at most $\exp(O(\epsilon))$. Indeed the quadratic exponential tail absorbs the factor $\exp(O(k\ln(2R)))$ at a log cost $O(k)$.

Now apply the [mixed energy bound (4)](multiplicative-energy-and-rich-lines-at-every-prime.md#the-maximum-on-each-direction) for the translates of $jA-jA$, which are translates of $(2j)A$. Its error factor is $\exp(O(\epsilon))$ here by the [winning rank bound used in (6)](a-poisson-integral-of-the-multiplicative-spectrum-and-the-abel-sum.md#at-one-length). We have $`|(2j)A|\le |jA|\exp(O(\epsilon))`$ by (5) and $`|(2j)A|^2<p`$. Expanding the four factors gives

~~~math
       \sum_{y\ne0}(C(y)-1)^2\le (1+n)|jA|^2\exp(O(\epsilon)).
~~~

Subtracting the mean over $y\ne0$ can only decrease the sum of squares. Divide by $`(C(1)-c_0)^2`$ and use Parseval on the multiplicative group to obtain (10).

As a result, under failure the [simultaneous law (13)–(14)](a-poisson-integral-of-the-multiplicative-spectrum-and-the-abel-sum.md#a-common-exponential-law-on-a-growing-interval) also applies to (8) and the log correlations in (10). More precisely one may replace the log ratio in (14) by either expression, uniformly over the indicated $j$, on a common sequence of endpoints. To see this, the extra absolute error at any delay is $O(s^{\delta/2}Z+\ln(2n))$ by (8), (10) and the original short-shift formula. In the proof of (13), decrease the exponent in the majorant error to at most $\delta/2$ and take the mesh exponent sufficiently small as there. The extra error with the largest delay weight $M^2$ is then summable with the same positive power saving used in that proof. This forces the constrained additive survival law, but does not yet exclude it.
