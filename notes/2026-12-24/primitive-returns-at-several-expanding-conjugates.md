# Primitive returns at several expanding conjugates

Take a nonempty conjugation-invariant set $E$ of at most $m$ distinct conjugates of one algebraic number, all of modulus greater than one, and write

~~~math
                       h=\sum_{z\in E}\ln|z|.
~~~

A return is a multiset of terms $\pm X^j$ with integer exponents whose sum vanishes on $E$. Require that no proper nonempty submultiset is a return. Let $`A_k(E)`$ count such primitive multisets of size $k$, up to translation and simultaneous sign reversal. Repetitions are allowed and the span is unrestricted.

**Theorem.** For every fixed $m$ and $\epsilon>0$, uniformly in the angles, rates of expansion and distances between roots, whenever $h$ is sufficiently small depending only on $m,\epsilon$,

~~~math
             \boxed{\displaystyle
               A_k(E)\le C_{m,\epsilon}
                      \left(\frac{2(1+\epsilon)}{h}\right)^{k-2}
                   \quad(k\ge2).}                                    \tag{1}
~~~

The sum in $h$ counts both members of each nonreal pair. For a unit one may use **any** such subset of the expanding conjugates. This extends the [planar calculation](primitive-returns-at-a-nonreal-expanding-conjugate.md) to a simultaneous reading. The proof keeps all limiting directions by using polynomial coordinates on nearby roots. A spanning family of rotated vectors supplies the integrability needed for the sharp factor $2$.

For the [Gaussian moment problem](where-the-gaussian-moments-must-break-down.md#an-exact-transition-when-one-root-or-pair-carries-the-measure) this yields the same transition whenever the normalized log masses are tight. It also gives the first correction below the transition, including a bound on the number of unmatched slots. The precise statements appear [below](#the-first-correction-to-the-gaussian-moments).

## Coordinates for simultaneous evaluation

Argue by subsequences as $h\to0$. If (1) failed for some $m,\epsilon$, we could arrange that the ratio to the power on the right tends to infinity. Label the roots along a subsequence of constant cardinality and fixed conjugation action. Pass to limits $`a_j=\lim(\ln|z_j|)/h`$. Retain only indices with $`a_j>0`$, so $`\sum a_j=1`$ on the retained set.

Any signed Laurent polynomial vanishing at a single one of the conjugates vanishes at all of them. Thus deleting these roots preserves both returns and primitivity. The proof also works for arbitrary simultaneous readings if each $`\ln|z_j|`$ is at least a fixed positive fraction of $h$, with constants allowed to depend on that fraction. In this case no coordinate is deleted.

Write $`\theta_j=\arg z_j`$ modulo $2\pi$. After passing to a further subsequence all pairwise angular distances divided by $h$ have limits, possibly infinite. Partition the retained roots into classes with angular differences $O(h)$. A class fixed by conjugation has angles within $O(h)$ of either zero or $\pi$, and we take that angle as its center $`\theta_C`$. For two classes paired by conjugation choose one of the classes and take a member's angle as its center, with the negative center in the other class. Use coordinates only for the chosen one of each pair, working over $\mathbb C$ there and over $\mathbb R$ in each fixed class.

Let $\theta$ be the vector of centers so obtained. Take a subsequence so that for every integer vector $l$ either the principal representative of $l\cdot\theta$ divided by $h$ has a finite limit, or its absolute value divided by $h$ tends to infinity. The first set of vectors is a subgroup $\Lambda$, and the limits there define an additive map. Extend it to a real linear functional $l\mapsto l\cdot b$ by taking a basis of the subgroup. In particular $`b_C=0`$ in every fixed class by testing twice its coordinate. Put $\phi=\theta-hb$.

For each class take the finite-dimensional polynomial space modulo the monic polynomial with roots

~~~math
       \lambda_{j,h}=\frac{\ln|z_j|}{h}
                 +\mathrm i \frac{\arg(z_j e^{-\mathrm i\phi_C})}{h}
                            \qquad (j\in C).
~~~

The displayed arguments are principal. These roots are bounded and converge along a further subsequence. The polynomial is real in the fixed classes. Use the monomial basis up to degree $`|C|-1`$, writing $`T_h`$ for multiplication by the variable in these quotients together, and $v$ for the vector with constant polynomial one in each class. These real linear operators converge to $T$ even if several limiting polynomial roots coincide. The evaluation of the power $X^j$ on the retained set is represented exactly by

~~~math
             U_h^j A_h(hj)v,\qquad
             A_h(s)=\exp(sT_h),\qquad
             U_h=(e^{\mathrm i\phi_C})_C .                           \tag{2}
~~~

Indeed exponentiating multiplication acts pointwise by exponentiating each evaluation, and the distinct nodes at each finite stage give injective evaluation. Negative integer exponents are allowed. The group of coordinatewise phases acts by scalars on the class spaces, real signs in the fixed classes.

Let $G$ be the subgroup of the torus annihilated by all characters $l\in\Lambda$, with Haar probability $dU$. For $A(s)=\exp(sT)$, continuous $\Phi$ supported in a bounded range of $s\ge0$ and locally uniformly in $x$,

~~~math
        h\sum_{d\ge0}\Phi(hd,U_h^d A_h(hd)x)
           \longrightarrow
           \int_0^\infty\int_G\Phi(s,U A(s)x)\,dU\,ds .              \tag{3}
~~~

To check this, a character in $\Lambda$ has phase $o(h)$ at $`U_h`$. Each other character has geometric sums over intervals of absolute value $o(1/h)$, since $`|1-\exp(\mathrm i l\cdot\phi)|/h\to\infty`$. These limits give exactly Haar measure. Indeed every weak limit of the empirical phase law up to $1/h$ is supported on $G$, and has Fourier coefficients one on $\Lambda$ and zero elsewhere. Translation by any element of $G$ preserves these coefficients. Trigonometric approximation and ordinary Riemann sums now prove (3).

### A common norm and a spanning family

In the underlying real space $V$, let $`V_a`$ denote the spectral subspace of $T$ for the eigenvalues with real part $a$. Use the real generalized eigenspaces, grouping conjugate eigenvalues together. For $`d_a=\dim_{\mathbb R} V_a`$,

~~~math
                         \sum_a a d_a=1 .
~~~

The projections in this direct sum are polynomials in $T$ by the Chinese remainder theorem for the real primary factors. Start with a phase-invariant inner product making these subspaces orthogonal, for instance by summing the ordinary coordinate inner products after these projections. Change the inner product to

~~~math
            \langle x,y\rangle=\int_0^\infty
            \langle e^{-sT}x,e^{-sT}y\rangle_0\,ds .
~~~

This converges by exponential decay times a polynomial. It is positive definite, phase invariant and still makes the $`V_a`$ orthogonal. Rescale so $`|v|=1`$. Differentiation in $s$ and integration at the endpoints give strict positivity of the symmetric part of $T$ in this norm. Consequently for constants $`0<c_0<C_0`$, for $`B=A,A_h`$ and all sufficiently small $h$,

~~~math
            c_0\le \frac{d}{ds}\ln|B(s)x|\le C_0
                             \qquad (x\ne0).                         \tag{4}
~~~

Put $`L=\mathop{\mathrm{span}}_{\mathbb R}\{T^j v:j\ge0\}`$ and $`L_a=L\cap V_a`$, so $`L=\bigoplus_a L_a`$. Then

~~~math
                \mathop{\mathrm{span}}_{U\in G} U L_a=V_a .             \tag{5}
~~~

Indeed in the complexification each class and its conjugate, if separate, has its own character on $G$. Two such characters can agree only if the original centers differed by $O(h)$ by the Fourier calculation in (3), in which case the roots belonged to the same class. This also separates each nonreal class from its conjugate. A fixed class contributes only one summand. Averaging $U T^j v$ against the inverse character isolates the component in a single class. There the constant polynomial is cyclic for multiplication, even with repeated limiting nodes. This proves spanning on the complexification and hence on the real space. Apply the polynomial projections onto the $`V_a`$ to get (5).

## The Fourier estimate

For $`0<\gamma<1`$ let $W=\sigma Uv$ with a uniform sign and independent Haar $U$. Put $\chi(\xi)=\mathbb E\cos\langle\xi,W\rangle$. Use the [Poisson representation (7) and (8)](primitive-returns-at-a-nonreal-expanding-conjugate.md#a-positive-function-for-the-integral-operator) in the Euclidean space just chosen, with zero discount, $v$ in place of the first unit vector, and $`f_0(x)=e^{-|x|^2}`$. It gives the Fourier transforms

~~~math
      \widehat R_t(\xi)=\widehat f_0(\xi)\chi(\xi)
           \exp\left(\gamma\int_0^t \chi(A(s)^*\xi)\,ds\right).        \tag{6}
~~~

The representation works verbatim because the phase group is orthogonal and commutes with the flow. We show that these transforms have a common integrable majorant even after multiplication by a polynomial, and that

~~~math
            \|\widehat R_t-\widehat R_u\|_1\ll e^{-\kappa u}
                                    \qquad(t\ge u\ge0)               \tag{7}
~~~

for some $\kappa>0$. The key is to use the sum $`\sum_a a d_a`$, even if a single continuous orbit spans only a small part of $V$.

### Controlling a unit interval

Take $\delta>0$ smaller than every $a$ and write $l=\dim L$. On any subinterval of $[j,j+1]$, for integer $j\ge0$, the absolute value of the integral of $\exp(\mathrm i\langle\xi,U A(s)v\rangle)$ is at most

~~~math
           \min\left(1,C_\delta
             \left[\max_a e^{(a-\delta)j}|P_{U L_a}\xi|\right]^{-1/l}
              \right),                                               \tag{8}
~~~

where $P$ denotes orthogonal projection. Indeed, at $s=j+r$ the phase is $\langle\zeta,A(r)v\rangle$ with $`\zeta=(A(j)|_L)^* P_L U^{-1}\xi`$. The norm of $\zeta$ is at least a constant times the maximum in (8), since on $`L_a`$ the norm of $A(-j)$ is $`O_\delta(e^{-(a-\delta)j})`$ by the Jordan form.

For a unit direction in $L$ the first $l$ derivatives of the projected curve cannot simultaneously vanish. The vectors $Tv,\ldots,T^l v$ are a basis of $L$ by invertibility and cyclicity, and $A(r)$ preserves this property. Compactness and bounded derivatives give a subdivision into boundedly many intervals, on each of which a derivative of order $1\le b\le l$ is bounded away from zero. The oscillatory integral at frequency $`R=|\zeta|\ge1`$ there is $O(R^{-1/b})$. For $b=1$ integrate by parts using bounded second derivative. For $b\ge2$ rescale the lower derivative bound to one, omit the interval where the derivative of order $b-1$ has magnitude below $R^{-1/b}$, and apply the order $b-1$ estimate at frequency $R^{1-1/b}$ on both remaining intervals. For the last step from order two to one the first derivative is monotone, so integration by parts uses just its lower bound. This proves (8).

### The spanning argument

Summing (8) first for a single rate and then taking the best rate shows that the exponent in (6) is at most

~~~math
        C+\gamma\int_G\min_a
               \frac{\ln^+(1/|P_{U L_a}\xi|)}{a-\delta}\,dU .
~~~

Bound the minimum by the average with weights $`a d_a`$. Choose $\delta$ sufficiently small that $`\beta=\max_a\gamma a/(a-\delta)<1`$. By (5) choose a unit basis $`w_{a,i}`$ of $`V_a`$ for which $`w_{a,i}\in U_{a,i}L_a`$ with $`U_{a,i}\in G`$. The vectors need not be mutually orthogonal. By Haar invariance,

~~~math
 \begin{aligned}
 d_a\int_G\ln^+(1/|P_{U L_a}\xi|)\,dU
       &\le \int_G\sum_{i=1}^{d_a}
                \ln^+(1/|\langle\xi,U w_{a,i}\rangle|)\,dU .
 \end{aligned}
~~~

For each term change $U$ on the left to $`U U_{a,i}`$. Jensen's inequality now bounds the exponential factor in (6) by

~~~math
           C\int_G \prod_{a,i}
                  \max(1,|\langle\xi,U w_{a,i}\rangle|^{-\beta})
                         \,dU .                                     \tag{9}
~~~

Choose $p>1$ with $`p\beta<1`$. Expression (9) belongs to $L^p$ against any Gaussian weight. Indeed use Jensen once more and change variables to the coordinates $`\langle\xi,U w_{a,i}\rangle`$. The matrix is nonsingular with fixed singular values independent of $U$. The integral is bounded by a product of one-dimensional integrals with singularities of order $`p\beta<1`$.

For (7), the norm of $\zeta$ in the proof of (8) is also at least $`e^{c_0j}|\langle\xi,Uv\rangle|`$ by (4). Thus for fixed $U$ the integral from $u$ to $t$ is exponentially small unless $`|\langle\xi,Uv\rangle|\le e^{-c_0u/2}`$. In that strip it is bounded in absolute value by $`C(1+\ln^+(1/|\langle\xi,Uv\rangle|))`$ by the same summation over intervals. Its norm in $L^{p/(p-1)}$ against any Gaussian weight is exponentially small, uniformly in $U$, by integrating in the single coordinate along $Uv$. Average in $U$ and use Hölder's inequality with (9) and the Gaussian factor in (6), bounding the change of an exponential by the change of its exponent times the larger exponential. This proves (7).

## The count

Here are details of the passage from this Fourier estimate to (1), to specify the uniformity in the arity. Use

~~~math
        T_* f(x)=\sum_{\sigma=\pm1}\int_0^\infty\int_G
                         f(UA(s)x+\sigma v)\,dU\,ds .
~~~

For every $c>2$ there exists a positive even continuous function $f$ off zero with $`T_* f\le c f`$. Near zero it is comparable to $`1+\ln^+(1/|x|)`$, and at infinity $`f(x)\sim b|x|^{-M}`$ for some $b>0$ and arbitrarily large fixed even $M$.

Indeed choose $`2/c<\gamma<1`$. The [resolvent and tail construction](primitive-returns-at-a-nonreal-expanding-conjugate.md#convergence-and-decay) gives

~~~math
         F=\sum_{j\ge0}(\gamma/2)^j T_*^j f_0
                   =f_0+\gamma\int_0^\infty R_t(A(t)x)\,dt .
~~~

For clarity, differentiation of (6) gives $`\|\nabla\widehat R_u\|_1\ll e^{(C_0+1)u}`$ by (4) and (9). Integrate by parts at $`u=c_0 t/(2(C_0+1))`$ and use (7). This bounds $`R_t(A(t)x)`$ by $`C\min(1,e^{-c_1t}(1+1/|x|))`$ for some $`c_1>0`$, giving continuity and the upper logarithmic bound. The first iterate of $`f_0`$ gives the lower logarithmic bound. The normalized Poisson sum has bounded moments of every order, by (4) and the integrability of $`e^{-c_0 s}`$ on the half-line. Thus for $`|x|\ge1`$ we also have $`R_t(A(t)x)\ll_B e^{\gamma t}|x|^{-B}`$ for each $B>0$. Splitting the integral at a large multiple of $`\ln|x|`$ gives decay faster than every power. Now $`T_*F=(2/\gamma)(F-f_0)`$. Add $`b(1+|x|^2)^{-M/2}`$ for sufficiently small $b>0$. Its image under $`T_*`$ grows at most logarithmically near zero and the limiting upper bound on its ratio at infinity is $`2/(M c_0)<c`$ by (4), as required.

Fix $c'>c$ and $`0<\eta<1/2`$. For all sufficiently small $h$ along the subsequence, when $`|x|>\eta`$,

~~~math
      h\sum_{d\ge0,\ \sigma=\pm1:\ |y|>\eta} f(y)
                   \le c'f(x),\qquad y=U_h^d A_h(hd)x+\sigma v .    \tag{10}
~~~

This follows from (3) by cutting off $f$ continuously inside $`|y|<\eta`$. On compact state ranges away from zero the tails are uniformly small by (4). At infinity the ratio of the left side to $f(x)$ is bounded by $`(2+o(1))h\sum_{d\ge0}\exp(-Mc_0hd)`$, as in the [integer gap comparison](primitive-returns-at-a-nonreal-expanding-conjugate.md#transfer-to-integer-gaps).

Use the [primitive replacement tree](primitive-returns-at-a-nonreal-expanding-conjugate.md#primitive-sums-of-unrestricted-span). Give a block with sum $X\ne0$ height $t$ determined by $`|A_h(-t)X|=1`$. If its first leaf has exponent $j$, the unit vector $`U_h^{-j} A_h(-t) X`$ is unchanged by translating all exponents. The height increases by $h$ per unit translation. Sort by decreasing height and replace the shortest prefix of blocks with normalized sum of norm at most $\eta$, using the last block's height. Continue to the zero sum at the root. Primitivity guarantees nonzero values before that. Repeated sites are harmless.

At each vertex, a transition between successive leaf children uses (10) when the residual must stay above $\eta$. A general transition has the form $`y=U_h^d A_h(s)x+\sigma w`$ with $`|w|=1`$, $s\ge0$ on a fixed translate of $h\mathbb Z$ and $d$ fixed for each such $s$ by the relative translations of the two children. The previous residual is normalized using the previous child's first exponent and height. Since $`U_h`$ is orthogonal, the [three estimates (13)](primitive-returns-at-a-nonreal-expanding-conjugate.md#primitive-sums-of-unrestricted-span) apply by (4). The sum of $f(y)$ over continuing choices is at most $C h^{-1}\ln^2(2/\eta)f(x)$. The number of final choices giving $`|y|\le\eta`$ is at most $C h^{-1}(h+\eta)f(x)$ and that giving $y=0$ at most $C f(x)$.

A plane tree with $k$ leaves and $b$ internal vertices has $k-1$ gaps, at most $2(b-1)$ of them adjacent to an internal child. The first sign of each vertex can be fixed, with its joint sign chosen at the parent. Relative translations and signs determine the entire multiset. Iterating gives at most

~~~math
           C h^{-(k-2)}(c')^{k-1}
                 [C(h+\eta)\ln^4(2/\eta)]^{b-1}
~~~

shapes per tree. There are at most $\binom{k+b-1}{b-1}\binom{k-2}{b-1}$ such trees by preorder and the sum of the arities minus one. As before the tree factor is at most $(1+\sqrt{C(h+\eta)\ln^4(2/\eta)})^{3k}$. Take $c'$ close to two, then $\eta$ small, then $h$ small. This proves (1).

## The first correction to the Gaussian moments

Consider nontorsion units with $H=\ln M(\alpha)\to0$. Suppose that for each $\delta>0$ a bounded number of expanding conjugates carry at least $(1-\delta)H$ for all sufficiently late units, where the bound can depend on $\delta$. This is the tightness condition on the normalized log masses. It includes a fixed number of expanding conjugates, whatever their angles and relative rates. The signed returns at the unit are unchanged when passing to any nonempty selection of conjugates.

Use $n$ sites and let $`V_k(u)`$ denote the total of $`u^k/\prod_i c_i^+!c_i^-!`$ over primitive signed multiplicity tables of size $k$ on the sites. For every fixed $`0<\lambda<1`$ and all $`0<u\le\lambda H/2`$,

~~~math
                      \sum_{k\ge3} V_k(u)\ll_\lambda n u^5 .        \tag{11}
~~~

Constants and thresholds may depend on the tightness bounds. To prove this, choose $\delta,\epsilon$ so $`\lambda(1+\epsilon)/(1-\delta)<1`$. Take $E$ carrying at least $(1-\delta)H$, adjoining the complex conjugates if necessary. Since a multiset has at most $n$ translates and two global signs, (1) bounds $`V_k(u)`$ by $Cnu^2 \theta^{k-2}$ for a fixed $`\theta<1`$, taking $u=\lambda H/2$.

For sufficiently small $H$ the unit is reciprocal by [Smyth's bound](../2026-12-18/two-distinct-four-term-relations-force-exponential-binary-growth.md#the-shape-forced-by-four-sites). Lengths three and four are absent. Indeed if the signed terms are $`y_i`$, then both $`\sum_i y_i`$ and $`\sum_i 1/y_i`$ vanish. For three terms the polynomial with those roots is a binomial, forcing a quotient of distinct terms to be a primitive cube root of unity, impossible for signed powers of a nontorsion unit. For four terms the polynomial is even, giving an opposite pair and contradicting primitivity.

For each $k\ge5$ the [rank-one estimate (3)](balanced-assignments-for-short-equations-and-half-matchings.md#counting-with-arbitrary-coefficients-and-varying-equations) gives $`V_k(u)\le n(2k)^{Ck}u^k`$, by normalizing one exponent and allowing all sign lists. Up to $k=\lceil B\ln(1/H)\rceil$ the consecutive bounds have ratio $O(uk^C)=o(1)$, so the sum is $O(nu^5)$. Beyond this cutoff the geometric bound is $O(nH^5)$ for $B$ sufficiently large. This proves (11) at the endpoint, and decreasing $u$ proves it throughout because all degrees are at least five.

In particular (11) gives the [full transition (12) and matching tail](where-the-gaussian-moments-must-break-down.md#an-exact-transition-when-one-root-or-pair-carries-the-measure) on all tight sequences. It replaces the only use there of the hypothesis on one root or pair. At weights strictly inside the range we obtain a further term.

Let $`M_r(q)`$ count pairs of ordered lists of length $r$ on the $n$ sites with equal sums at $\alpha$, weighted by $q^L$, where $`L=\sum_i\min(a_i,b_i)`$ counts disjoint identical matches and $`a_i,b_i`$ are the list multiplicities. Take $q>0$ fixed, and fix $`0<\lambda<1`$. Uniformly in integers $n,r$ with $1\le r\le \lambda^2 q n H^2/4$,

~~~math
 \boxed{\begin{aligned}
     \frac1r\ln\frac{M_r(q)}{r!\,n^r}
            &=\ln q-\frac{r-1}{4n}+O_{\lambda,q}((r/n)^{3/2}),
     \\ \mathbb E_q(1-L/r)&\ll_{\lambda,q} (r/n)^{3/2}.
 \end{aligned}}                                                       \tag{12}
~~~

Here $`\mathbb E_q`$ is the probability law proportional to $q^L$. These estimates carry over to any reduction on which the same lists give equality. In particular at $r=\lfloor K n s^2\rfloor$ on the [long reductions](where-the-gaussian-moments-must-break-down.md#the-two-parts-of-the-list) with $s\sim H$, every fixed $q>4K$ qualifies. The boundary $q=4K$ is excluded from (12).

### Keeping the exact count of identical matches

Write

~~~math
       d_j=[x^j]\left(\sum_{l\ge0}\frac{x^l}{(l!)^2}\right)^n .
~~~

The completely matched pairs contribute $`q^r(r!)^2d_r`$. For $1\le j\le r$,

~~~math
          \frac{j d_j}{d_{j-1}}
                    =n-\frac{j-1}{2}+O(j^2/n)
                    \ge n-\frac{j-1}{2}.                             \tag{13}
~~~

Indeed the ratio on the left is the expectation of $`\sum_i 1/(a_i+1)`$ under the law on $`\sum_i a_i=j-1`$ proportional to $`\prod_i(a_i!)^{-2}`$. This follows by removing one occurrence and summing over its possible sites. Use the identity

~~~math
       \frac{1}{a+1}=1-\frac a2+\frac{a(a-1)}{2(a+1)} .
~~~

It proves the lower bound immediately. For $j\ge3$ the expectation of $`\sum_i a_i(a_i-1)`$ is at most $`n d_{j-3}/d_{j-1}`$ by removing two occurrences in a site. The preceding lower bound used twice makes this $O(j^2/n)$, since $r/n=o(1)$. The smaller indices have zero remainder. Taking logs in (13) and summing gives

~~~math
          \ln\frac{r!d_r}{n^r}
                 =-\frac{r(r-1)}{4n}+O(r^3/n^2).                    \tag{14}
~~~

To compare with the entire moment, strip the $L$ identical matches from each returning pair of lists. If $L=r-j$, the leftover table has $j$ occurrences of each sign and no opposite pair. Write $`W_{2j}`$ for the sum of the reciprocal factorial products over these possible residual tables, with $`W_0=1`$. By factorial supermultiplicativity and the [decomposition into primitive tables](where-the-gaussian-moments-must-break-down.md#counting-primitive-pieces-with-the-factorials-retained),

~~~math
 \begin{aligned}
      1\le R(q):=\frac{M_r(q)}{q^r(r!)^2 d_r}
         &\le\sum_{j=0}^r q^{-j}\frac{d_{r-j}}{d_r} W_{2j},
      \\ \sum_{j\ge0} W_{2j}u^{2j}
         &\le\exp\left(\sum_{k\ge5}V_k(u)\right).
 \end{aligned}
~~~

Explicitly, for each table take one primitive decomposition. At a signed site occupied $d>0$ times by a type with $l$ copies, $(ld)!\ge(d!)^l l!$. Reserve one such site per type to pay for the multiplicity factorial, using supermultiplicativity between types at the same site. Summing over all multisets gives the exponential.

By (13), $`q^{-j}d_{r-j}/d_r\le u^{2j}`$ with $u^2=r/(q(n-r/2))$. For a fixed $\lambda'$ strictly between $\lambda$ and one, $u\le\lambda' H/2$ eventually. By (11),

~~~math
                   0\le\ln R(q)\ll n(r/n)^{5/2}.
~~~

Together with (14) this proves the first part of (12) without a logarithmic error in $n$. For a fixed small $t>0$ with $`\lambda e^{t/2}<1`$ the same estimate applies at $q e^{-t}$. Thus

~~~math
        \mathbb E_q e^{t(r-L)}
              =R(q e^{-t})/R(q)
              \le \exp\big(O_{\lambda,q}(n(r/n)^{5/2})\big).
~~~

Jensen's inequality proves the second part. The proof leaves open the corresponding uniform estimate when the expanding mass escapes every bounded collection, as well as a correction at the exact transition.

## Inside a window of relative width H

There is also a finite correction at the transition itself. Take the [long reductions and moment notation](where-the-gaussian-moments-must-break-down.md#the-two-parts-of-the-list) at units of degree $D$ with $H\to0$, choosing $n$ large enough that $D\ln(20n)=o(nH^4)$. All the counts below can equally be taken directly at the unit. Fix a real $c$ and take integers $r$ with

~~~math
                      4r/(nH^2)=1+cH+o(H) .
~~~

Here $rH^2\to\infty$. Write $T$ as in the [short-piece estimate (8)](where-the-gaussian-moments-must-break-down.md#even-allowing-many-short-relations), using a sufficiently small absolute exponent in the cutoff. Thus $T$ is the maximum fraction of slots that can be covered by disjoint primitive pieces of size at most $`s^{-a_0}`$, where $s\sim H$. At the unit one can just use $`H^{-a_0}`$. In particular $L/r\le T\le1$.

**Lower count.** Without any tightness assumption, at $q=e^{-tH}$ for each fixed real $t$,

~~~math
      \liminf\frac{1}{rH^2}
       \ln\frac{M_r(q)}{q^r r!\,n^r}
         \ \ge\ -\frac1{16}
                    +\frac12(c+t-\tfrac12)_+^2 .                     \tag{15}
~~~

At $t=0$ this forces an exponential excess on scale $rH^2$ above the exact diagonal count when $c>1/2$, and above $r!n^r$ when $c>1/2+1/\sqrt8$.

**Probability upper bound.** Again without tightness, use the uniform law on returning pairs at $q=1$. For every fixed $b\ge0$,

~~~math
     \limsup\frac{1}{rH^2}\ln\Pr(1-T\le bH)
             \le -\frac12(c-\tfrac12-b)_+^2.                                                   \tag{16}
~~~

This also bounds $\Pr(1-L/r\le bH)$. Both claims concern the first scale on which the calculation below detects an excess. They leave open a matching upper estimate on the entire moment at that scale.

### Lower count by two intervals

Fix $a>0$, take $j=\lfloor a H r\rfloor$ and $w=\lfloor 2j/H\rfloor$. On the first $w$ sites count pairs of returning lists of length $j$, allowing repetitions. Their number $`N_j`$ is at least $w^{2j}\exp(-2j-o(rH^2))$ by the conjugate box estimate, since $wH=2j+O(H)$ and $D\ln(20n)=o(rH^2)$. The expected number of their disjoint identical matches is at most

~~~math
                 j^2 w N_{j-1}/N_j
                      \le j^2 w N_j^{-1/j}=O(jH).
~~~

The second inequality follows from log convexity with $`N_0=1`$, keeping the width $w$ fixed. Thus we may restrict to pairs with at most $j\sqrt H$ matches at a loss of a factor $1-o(1)$.

On the remaining $n-w$ sites take completely matched lists of length $r-j$. Use all choices of the $j$ slots on each side for the first interval. In this family $r-L=j+O(j\sqrt H)$, so the weight divided by $q^r$ is $\exp((at+o(1))rH^2)$. Put $x=j/r$. Using (14) with width $n-w$, the log of the unweighted family size divided by $r!n^r$, all on scale $r$, is bounded below by

~~~math
 \begin{aligned}
   &\frac1r\ln\left[
      \binom rj^2
      \frac{w^{2j}e^{-2j}(r-j)!(n-w)^{r-j}}{r!\,n^r}
              \right]
         -\frac{(r-j)(r-j-1)}{4r(n-w)}+o(H^2)
   \\ &=x\ln\frac{4r}{nH^2}-x-(1-x)\ln(1-x)
                   +(1-x)\ln(1-w/n)-H^2/16+o(H^2)
   \\ &=H^2\left(a c-\frac{a^2}{2}-\frac a2-\frac1{16}\right)+o(H^2).
 \end{aligned}
~~~

Here $w/n=(a/2+o(1))H^2$ and $\ln r=o(rH^2)$. Allowing $a=0$ by taking the diagonal alone, add the weight and maximize over $a$. This proves (15).

### Upper bound for nearly complete matchings

Use the [moment-ratio argument (6)](where-the-gaussian-moments-must-break-down.md#a-quarter-of-the-positions-at-the-specified-order) with its functions $\Phi$ and $f(u)=\Phi(u)-2u(\ln u-1)$. The function $\Phi$ is convex with $\Phi(0)=0$, $f$ is concave, and $f(H/2)\ge-H\ln(H/2)$. The value at zero also follows from $0\ge\Phi(u)\ge 2u\ln(2u/H)-2u$ for $`0<u\le H/2`$ by putting all visits in the first fraction $2u/H$ of the width. For $j=r-O(Hr)$ with $j\le r$ put $u=(j-1)/n$. We have

~~~math
           (H/2-u)f'(u)\ge -H\ln(H/2)-f(u).
~~~

Write $`\Delta_r=r^{-1}\ln(M_r/(r!n^r))`$. We first bound $\Pr(1-L/r\le bH)$. If $`\Delta_r\ge\sqrt H`$, the event is already negligible. Indeed take $j=\lfloor bHr\rfloor$ and count the possible matchings of $r-j$ disjoint pairs. By log convexity $`M_j\le M_r^{j/r}`$. Hence

~~~math
 \begin{aligned}
       \Pr(L\ge r-j)
          &\le\binom rj^2(r-j)!\,n^{r-j}\frac{M_j}{M_r}
          \\ &\le\frac{(r)_j(r!)^{j/r}}{(j!)^2}
                            e^{-(r-j)\Delta_r}
           \le \exp\big(O_b(rH\ln(1/H))-(r-j)\sqrt H\big).
 \end{aligned}
~~~

For $j=0$ the prefactor is one. This log bound divided by $rH^2$ tends to $-\infty$.

We may therefore assume $`\Delta_r<\sqrt H`$. With $v=r/n$, Stirling's formula and the [finite error in (3)](../2026-12-20/halving-a-cayley-return-by-exchanging-two-prefixes.md#recovering-a-smooth-rate-with-a-finite-error) give

~~~math
                     \Phi(v)\le v(\ln v-1+o(1)).
~~~

By convexity from zero, $\Phi(u)\le (u/v)\Phi(v)$ for $`0<u\le v`$. Since $u/v=1+O(H)$ in the range $j=r-O(Hr)$ above, we get $f(u)\le u(1-\ln u)+o(H^2)$ uniformly. Substitution in the secant bound gives

~~~math
           f'(u)\ge -2\ln(H/2)
             +\frac{u(\ln(4u/H^2)-1)+o(H^2)}{H/2-u}
                  = -2\ln(H/2)-H/2+o(H) .
~~~

The finite error for the log ratio of moments is $O(\sqrt{D\ln(20n)/j})=o(H)$ by the choice of widths. Since $1/j=o(H)$, we have

~~~math
          j^2 \frac{M_{j-1}}{M_j}
                    \le (H^2/4)\exp(H/2+o(H)).
~~~

Consequently for $l=O(Hr)$ the expected number of disjoint matchings of $l$ identical pairs is

~~~math
             \frac{(r)_l^2}{l!} n^l\frac{M_{r-l}}{M_r}
                \le\frac{[r\exp((1/2-c)H+o(H))]^l}{l!}.
~~~

When $d=c-1/2-b>0$, take $l=\lfloor dHr\rfloor$ and divide by $\binom{\lceil r(1-bH)\rceil}{l}$ for the event $L/r\ge1-bH$. The log of this bound is

~~~math
           l(1/2-c+b)H+\frac{l^2}{2r}+o(rH^2)
                 =-\frac{d^2}2 rH^2+o(rH^2).
~~~

For $d\le0$ the trivial probability bound suffices. Finally let $U$ be the largest number of slots covered by disjoint primitive pieces of lengths three through $`s^{-a_0}`$. By the [multiset argument following (9)](where-the-gaussian-moments-must-break-down.md#even-allowing-many-short-relations), $\ln\mathbb E 2^U=O(nH^5)$, since lengths three and four are absent by reciprocity and the summand ratio is uniformly small. Thus $\Pr(U\ge r H^{3/2})$ has log divided by $rH^2$ tending to $-\infty$. Use $T\le L/r+U/(2r)$ and apply the preceding bound with $b$ increased by an arbitrarily small fixed amount. This proves (16).
