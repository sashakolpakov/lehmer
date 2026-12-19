# Excluding every fixed power collision by counting over the powered field

At the selected first binary crossings, **every fixed positive integer power eventually preserves the degree**. This includes first collisions of fiber size two or three. The conclusion holds for the actual minimizing units on the regular bands described below. No change of multiplier is needed.

The saving in the [determinant comparison](splitting-a-single-density-to-contract-colliding-powers.md#a-quantitative-comparison) can be much smaller than the original excess. We count the classes over the smaller field separately and bound the kernel of their sum in a product metric. The resulting error is small compared with the saving itself.

## Theorem and applications

For a nontorsion algebraic unit $z$ put

~~~math
  A_n(z)=\left\{\sum_{i=0}^{n-1}b_i z^i:b_i\in\{0,1\}\right\},
       \qquad S_n(z)=\ln|A_n(z)|.
~~~

For a monic polynomial $R$ of degree $d_R$ write $h_R=\ln M(R)$ and use its coefficient vectors to set

~~~math
 E_R(l)=\tfrac12\ln\det\mathop{\mathrm{Gram}}(R,TR,\ldots,T^{l-1}R)-lh_R.
~~~

This is nonnegative, nondecreasing and concave, with value zero at zero, by Jensen and consecutive orthogonalization.

**Theorem.** Take a sequence of widths $n\to\infty$ and nontorsion algebraic units $\beta$ with monic minimal polynomials $P$ of degree $d$, log measures $H=h_P$ and $S=S_n(\beta)$. Assume

~~~math
 \begin{gathered}
  S/n\longrightarrow0,\qquad nH\sim S,\qquad E_P(n)=o(S),
        \\ S_n(z)\ge S-o(d)\quad\text{uniformly over nontorsion algebraic units }z .
 \end{gathered}                                                        \tag{1}
~~~

Assume also that the positive exponents occurring in $P$ have gcd one and $H$ is strictly less than twice the least positive log measure of an algebraic unit of degree at most $d$. For each fixed positive integer $N$, eventually

~~~math
     \boxed{\displaystyle
       \mathbb Q(\beta^q)=\mathbb Q(\beta)\qquad (1\le q\le N).}       \tag{2}
~~~

Two applications give the hypotheses.

* At the [selected first crossings](all-strides-at-the-first-binary-crossing.md#selecting-entire-intervals-of-thresholds), let $n=v_k$ and take any crossing unit. The degree cutoff gives $H\sim(\ln2)/k$ and the strict comparison with twice the minimum. At width $n-1$ every nontorsion unit has log count at least $(n-1)(\ln2)/k>S-(\ln2)/k$. The [exponent gcd argument](all-strides-at-the-first-binary-crossing.md#the-possible-degrees-of-powers-at-a-first-crossing) and [excess calculation (5)](excluding-growing-composite-power-collisions-at-the-first-binary-crossing.md#the-excess-available-at-the-crossing) give the remaining hypotheses.
* At **any exact minimum** over nontorsion units with $S/n\to0$ and $d\ln(2n)=o(S)$ the other hypotheses follow. Indeed $nH\le S$ by [the fixed cutoff](ordinary-binary-growth-at-powers-of-every-multiplier-below-the-cutoff.md#a-small-count-at-another-power), and $S\le nH+d\ln(4n)$ by embedding boxes. The same boxes exclude a unit of at most this degree and log measure at most $H/2$. If $P=P_0(T^a)$ with $a>1$, splitting by the $a$ classes gives an exact product of counts at $\beta^a$ by field degrees. Concatenating the blocks at $\beta^a$ strictly decreases that product by [the strict concatenation argument at (6)](a-local-descent-and-a-summable-bound-for-all-marked-classes.md#large-relative-degree-gives-a-smaller-multiplier), which only uses a binary collision in the first $\lfloor n/2\rfloor$ positions and a nonzero multiplier. Here the concatenated log count is at most $S=o(n)$ before strictness is invoked. Finally $E_P(n)=O(d\ln(2n))$ by applying embedding boxes to the continuous cube of width $n+d$. In the power basis its image has volume at least $\exp(nH+E_P(n))$ by (3) below. In real and complex embedding coordinates the volume is at most $e^{(n+d)H}(2(n+d))^d$ using coordinate ranges, and the basis change has determinant $`2^{-r_2}\sqrt{|\mathop{\mathrm{disc}} P|}`$ with $r_2$ complex pairs.

The second case applies in particular to the [selected irreducible minima (1)–(2)](selecting-an-irreducible-polynomial-at-the-original-prime-width.md#the-conclusion-at-one-prime). It also applies to the native minimizing lifts of every absolute minimizing pair on the [regular bands of (11)](a-local-descent-and-a-summable-bound-for-all-marked-classes.md#all-widths-in-almost-every-dyadic-band) if uniform growth fails. There the proof gives $d\ln(2n)=o(S)$ and agreement of the binary count at the native and prime minima. All assertions over minimizing choices follow by taking arbitrary sequences of those choices.

## Volumes and a first collision

For monic integral $R$ with unit constant term and $w\ge d_R$, write $V_w(R)$ for the log volume of the centered unit cube of width $w$ mapped to remainders modulo $R$, in the integral power basis. Let $Z_w(R)$ be its orthogonal projection off the fitting multiples of $R$ in coefficient space. Then

~~~math
 \begin{aligned}
 V_w(R)&=(w-d_R)h_R+E_R(w-d_R)+\ln\mathop{\mathrm{vol}} Z_w(R),
 \\ U_w(R)&=\frac12\sum_{R(z)=0}
          \ln^+\left(\frac{\min(w,1/|\ln|z||)}{d_R}\right),
                    \qquad 1/0=\infty .
 \end{aligned}                                                        \tag{3}
~~~

The Jacobian on the orthogonal complement is the covolume of the fitting shifts, since those shifts and the first $d_R$ coordinate vectors form a unimodular basis. The projected volume is at least one by the maximal minor formula for a zonotope, since the squared minors of an orthonormal row matrix sum to one. If $R$ is the minimal polynomial of $z$ then $S_w(z)\le V_w(R)+d_R\ln2$ by adjoining unit cells. We use the [ordinary volume inequalities (23)](two-blocks-suffice-for-the-loss-at-a-single-multiplier.md#retaining-the-full-support-excess-at-every-later-width) and [radial estimate (7)](the-joint-cost-of-power-readings-after-keeping-every-shorter-tail.md#an-upper-bound-from-the-recurrence-space),

~~~math
 \begin{aligned}
 U_w(R)-O(d_R)&\le\ln\mathop{\mathrm{vol}}Z_w(R)
  \le U_w(R)+O\big(d_R(1+h_R+\ln(1+E_R(w)/d_R))\big),
 \\ U_w(R)&\le E_R(w)+O(d_R(1+h_R)).
 \end{aligned}                                                        \tag{4}
~~~

Suppose (2) fails. Pass to a fixed first collision $q$, so raising conjugates to $q$ identifies two of them but every proper divisor acts injectively. Write $e_v=[\mathbb Q(\beta):\mathbb Q(\beta^v)]$. The [degree divisor formula (5)](../2026-12-18/a-divisor-list-for-all-powers-of-small-log-measure.md#when-the-original-log-measure-is-less-than-twice-the-minimum) gives

~~~math
        e_v\mid v,\qquad e_v\mid2\varphi(\mathop{\mathrm{rad}}(v/e_v)).
~~~

In a fiber of the $`q`$th power the occupied positions modulo $q$ differ by units, by first collision. Thus $e_q$ is at most the least prime divisor $p$ of $q$, and as $e_q>1$ divides $q$ it equals $p$. Moreover $q>p$ since full substitution is excluded.

Set $g=\beta^q$, $E=\mathbb Q(g)$, $f=d/p$, $m=\lfloor n/q\rfloor$, and let $G$ be the minimal polynomial of $g$. Thus $[E:\mathbb Q]=f$ and $h_G=qH/p$. Use the smaller scale

~~~math
              Y=E_G(m),\qquad d=o(Y),\qquad Y=o(S).                  \tag{5}
~~~

Indeed $d\le S/\ln2$ by independence of the first $d$ powers, since $S=o(n)$, so $m/f\to\infty$. Apply the [fourth-root bound (2)](../2026-12-18/a-degree-uniform-fourth-root-bound-by-sorting-the-rotated-shifts.md) to $G$ with $\lfloor f\min(m/f,1/h_G)\rfloor$ shifts. The linear term is at most $f$ and the log volume divided by $f$ tends to infinity, proving the first comparison by monotonicity. For the second use [interleaving (8)](../2026-12-18/interleaving-the-local-depths-at-a-powered-multiplier.md#distributing-the-excess-over-all-powered-polynomials) on $P$ at the fixed exponent $q$ with block width $2n$. Its first powered layer is $G$, so $E_G(n)\le E_P(2qn)+qdH=o(S)$ by subadditivity.

Throughout the rest of the proof constants can depend on this fixed $q$.

## Accuracy for one class

We claim that

~~~math
                   S_m(g)=V_m(G)+o(Y).                              \tag{6}
~~~

By (3)–(5), $S_m(g)\le m h_G+O(Y)$, $m h_G\sim S/p$. Let $F$ be the primitive gcd of the rows of the greatest-rank minimizing relation lattice at threshold $\ln\sqrt 2$ for $g$ at width $m$. It is a multiple of $G$. By the [full gcd estimates (3)](two-blocks-suffice-for-the-loss-at-a-single-multiplier.md#the-volume-to-be-kept),

~~~math
  0\lt S_m(g)-mh_F=O(Y),\qquad d_F=o(Y),\qquad E_F(m)=O(Y).
~~~

Write $C=F/G$. Then $mh_C=O(Y)$ and $E_C(m)=O(Y)$ by the [signed combination estimate (6)](one-representative-per-power-fiber-at-a-binary-minimum.md#averaging-the-cost-over-rotations). If $C$ had a nontorsion root, its binary readings at width $n$ would be determined by remainders modulo $C$. Their log count is at most $V_n(C)+d_C\ln2=O(Y)$ by (3)–(4) and subadditivity at the bounded ratio $n/m$. This contradicts (1) and (5). Hence $C$ is cyclotomic, allowing $C=1$.

We spell out the use of the [cyclotomic removal calculation (8)–(14)](the-size-of-a-power-fiber-at-arbitrary-exponents.md#the-entire-shift-excess-after-removing-the-cyclotomic-factors) at scale $Y$. In that argument we have width $m$, nontorsion part $G$ and excess $S_m(g)-mh_G=O(Y)$. The scalar product rules there apply with error $o(Y)$ since the degrees are $o(Y)$ and the excesses are $O(Y)$. The cyclotomic splitting estimate (13) there has the same inputs. The only additional requirement for the negative correlation argument is an arbitrarily large fixed list of large primes where the powered roots of $G$ are distinct, the different powered polynomials are coprime, and each has excess bounded by an absolute multiple of $Y$.

Take any sufficiently large fixed list of distinct primes $l$ in $[M,2M]$ with $M>q$, and put $v=q\prod l$. The displayed divisibilities for $e_v$ force $e_v\mid q$ since no listed prime divides another minus one or a prime factor of $q$ minus one. For any listed $l$ at which $G$ has a collision, $e_{ql}>e_q$. For every $w\mid v$ divisible by $ql$, we then have $e_w/e_{w/l}\ge2$. Indeed two distinct $`l`$th-power-colliding conjugates of $g$ have ratio of exact order $l$, and lifting them to conjugates of $\beta$ gives equal $`w`$th powers but different $`(w/l)`$th powers. Removing such primes successively shows that at most $\log_2 q$ of them need to be discarded. For the remaining ones the powered polynomials are pairwise coprime by distinct absolute logarithmic heights $lh_G/f$. The interleaving estimate at $l$ and [additive width comparison (8)](../2026-12-18/a-tauberian-cutoff-for-the-angular-frequencies-of-the-gram-determinant.md#comparing-widths-with-no-accumulated-degree-error) give

~~~math
       E_{G^{[l]}}(m)\le E_G(2lm)+flh_G=Y+o(Y)
~~~

with the inequality understood as an upper bound. Here $G^{[l]}$ raises roots to the $`l`$th power. The list is fixed before taking the limit, so a subset can be discarded separately at each index.

The [negative correlation argument](the-size-of-a-power-fiber-at-arbitrary-exponents.md#negative-correlation-would-repeat-at-every-large-prime) now gives $E_F(m)=Y+E_C(m)+o(Y)$. The trial of fitting multiples of $G$ at the original threshold gives $E_F(m)\le Y+o(Y)$ as in its last paragraph. Hence $E_C(m)=o(Y)$. In the [projected volume calculation following (14)](the-size-of-a-power-fiber-at-arbitrary-exponents.md#computing-the-projected-volume-and-the-joint-excess), use the same width $m$ throughout and the single remainder reading modulo $G$, exactly the reading at $g$. The remaining projected relations have rank $d_C$, with $d_C\ln(m/d_C)=o(Y)$ by the cyclotomic determinant bound, understood as zero for $C=1$. Their effect on the log volume is $o(Y)$ by that calculation. It gives

~~~math
                S_m(g)=m h_G+Y+U_m(G)+o(Y).
~~~

The right side is $V_m(G)+o(Y)$ by (3)–(5), since $E_G(m)-E_G(m-f)\le(f/m)Y$ by concavity. This proves (6).

## Passing the accuracy through the sum of classes

Put $N_0=qm$. We prove the sharper lower bound

~~~math
                 S_{N_0}(\beta)\ge V_{N_0}(P)-o(Y).                  \tag{7}
~~~

Let $R=\mathbb Z[g]$ and consider the surjection

~~~math
  \Psi:R^q\longrightarrow\mathbb Z[\beta],\qquad
        (z_i)_{0\le i\lt q}\longmapsto\sum_{i=0}^{q-1}\beta^i z_i ,
             \qquad \mathcal K=\ker\Psi .
~~~

It is onto by grouping powers modulo $q$. Over $E$, the kernel has dimension $q-p$, since $[\mathbb Q(\beta):E]=p$. We use the product of the [Lewis metrics](lifting-masks-at-the-actual-log-support.md#a-metric-for-the-entire-word) on the $q$ copies of $R$. For widths $w$ from $m$ through $m+qf$ let $D_w$ be minus the log covolume of $R$ in its metric, which uses the first $w$ columns in the power basis of $g$. The [metric properties and volume bound (5)](all-ideals-at-a-single-slow-binary-word.md#two-lattice-costs-in-one-metric) give the following facts.

* Each vector with coefficients of modulus at most one on the first $w$ powers has norm at most $\sqrt f$. Both the identity and multiplication by $g$ contract from width $w$ to $w+1$.
* $D_w=V_w(G)+O(f)=V_m(G)+o(Y)$. Indeed on these widths the linear term varies by $O_q(f)$, the excess by $o(Y)$ by concavity, and the radial sum by at most $(f/2)\ln(w/m)$. The other errors in (4) are $o(Y)$.

For a sublattice $J$ of $R^q$ write $\det_w J$ for its covolume in its span and put

~~~math
              F_w=\max_{J\subseteq\mathcal K}(-\ln\det_w J)
~~~

including zero with determinant one. A fiber of $\Psi$ on the independent choices $A_m(g)^q$ has log size at most $F_m+O_q(f)$. Indeed subtract a fixed tuple to get lattice points of norm at most $\sqrt{qf}$ in $\mathcal K$, and use the [Gaussian ball bound (2)](linear-equations-on-several-binary-words.md#counting-in-balls).

We claim

~~~math
                   F_m\le qV_m(G)-V_{N_0}(P)+o(Y).                   \tag{8}
~~~

The kernel is stable under the two contractions above. Thus the [argument with consecutive widths](all-ideals-at-a-single-slow-binary-word.md#the-contribution-of-an-invariant-subspace) gives a width $w$ through $m+qf$ at which the greatest-rank optimizing lattice has invariant rational span. Explicitly, the optimizer and its multiple by $g$ are included in the next optimizer. Otherwise the projection off the next span would give a positive-rank sublattice of determinant strictly above one, though it is a contraction of a quotient of determinant at most one. Primitivity gives inclusion once the image lies in the span. The ranks must coincide at some consecutive widths since the kernel has rank $(q-p)f$. At that step the span is an $E$-space since $\mathbb Q[g]=E$. Also $F_m\le F_w$ by contraction.

If this span has dimension $r<q-p$ over $E$, project isomorphically to $r$ coordinates by choosing a nonzero minor. This is a contraction onto a full-rank sublattice of $R^r$. Thus $F_w\le rD_w$. This is smaller than the right side of (8) for all sufficiently large indices. Indeed by (1), (3)–(5),

~~~math
        V_m(G)\sim S/p,\qquad V_{N_0}(P)\sim S,\qquad
                qV_m(G)-V_{N_0}(P)=(q-p+o(1))S/p .
~~~

If the span is the full kernel, the maximizing lattice is $\mathcal K$ by primitivity. Give the target of $\Psi$ the quotient Euclidean metric at $w$, and let $D_{\rm out}$ be minus the log covolume of $\mathbb Z[\beta]$ there. The covolume formula gives $F_w=qD_w-D_{\rm out}$. The image of the centered cube of width $N_0$ at $\beta$ lies in a ball of radius $\sqrt{qf}$ in the quotient metric, by grouping the $q$ classes of width $m\le w$. This ball in dimension $d=pf$ has log volume at most $O_q(d)$. The cube image has log volume $V_{N_0}(P)-D_{\rm out}$ in the same metric. Thus $D_{\rm out}\ge V_{N_0}(P)-O_q(d)$, proving (8) also in this case.

Finally the image of the binary product under $\Psi$ is precisely $A_{N_0}(\beta)$. Subtracting the log bound for a fiber from $qS_m(g)$ and applying (6) and (8) proves (7).

## A competing unit in the smaller field

Let $\eta=N_{\mathbb Q(\beta)/E}(\beta)$ have minimal polynomial $B$. Put $l=q/p$. The occupied positions in each fiber cover every residue modulo $p$ once, so multiplying the phases gives

~~~math
        \eta^l=(-1)^{p-1}g,\qquad d_B=f,\qquad h_B=H .
~~~

Indeed this identity gives equality of the fields, and each conjugate modulus of $\eta$ is a $`p`$th power of the corresponding common modulus in the fiber.

We need the following upper bound with error on the **smaller** scale,

~~~math
           S_n(\eta)\le nH+E_B(n)+U_n(B)+o(Y).                       \tag{9}
~~~

Using just (4) for $B$ could incur a cost involving $E_B(n)$ inside the logarithm. Instead take the monic normalization $C_0$ of $G((-1)^{p-1}T^l)$. Its roots include all those of $B$ and are simple. Its degree is $a=lf$, its log measure is $h_G$, and by orthogonal classes of shifts

~~~math
             E_{C_0}(n)\le lE_G(\lceil n/l\rceil)=O_q(Y).
~~~

Use the [effective lengths (14)–(15)](the-joint-cost-of-power-readings-after-keeping-every-shorter-tail.md#effective-lengths-of-recurrence-subspaces) of the roots of $C_0$ at width $n$. Denote these by $T_i\ge1$, and put $L_i=\min(n,1/|\ln|z_i||)$ at each root. The definition gives $T_i\ge\max(1,L_i/a)$, so applying (14) to the whole list bounds the sum of nonnegative differences,

~~~math
   \sum_i\big(\ln T_i-\ln^+(L_i/a)\big)
                \ll a(1+h_G+\ln(1+E_{C_0}(n)/a))=o(Y).
~~~

By the radial bound (4) we also have $\sum_i\ln T_i=O_q(Y)$. Keep the lengths assigned by $C_0$ to the roots of $B$. The recurrence subspace from any of these roots of length at most $T$ lies in the ambient subspace for that cutoff. Thus the one-norm of a vector in it is at most $O(\sqrt{aT})$ times its two-norm by (15) there.

For completeness group these retained roots by $j=\lceil\log_2 T_i\rceil$, with counts $b_j$. In each orthogonal difference of the corresponding nested subspaces the projected cube lies in a ball of radius $O(\sqrt{a2^j})$ by the one-norm estimate. As in [the successive projections bound](the-joint-cost-of-power-readings-after-keeping-every-shorter-tail.md#volume-by-successive-orthogonal-projections), taking volumes gives

~~~math
     \ln\mathop{\mathrm{vol}}Z_n(B)
      \le O_q(f)+\tfrac12\sum_{b_j>0}b_j\ln(f/b_j)
                    +\tfrac12\sum_{B(z_i)=0}\ln T_i .
~~~

The middle sum is $o(Y)$ by comparison with geometric probabilities proportional to $e^{-\epsilon j}$, taking $\epsilon=f/Y$. Indeed it is at most $f\ln(2/\epsilon)+\epsilon\sum_j j b_j$ and $\sum_j j b_j=O_q(Y)$. The last term is at most $U_n(B)+o(Y)$ by the nonnegative differences above and $f\le a$. Equations (3) and (5) now prove (9).

## The strict decrease

Apply the [single-density contraction (1)](splitting-a-single-density-to-contract-colliding-powers.md#a-quantitative-comparison) at $n$ shifts. Its width requirement holds since $d=o(n)$ and $q$ is fixed. It gives

~~~math
           E_B(n)+\frac{p-1}{4}Y\le E_P(n)+O_q(d).
~~~

Also $U_n(B)\le U_n(P)/p+(d/2p)\ln p$ by the conjugate moduli. By (7), (3) and the lower bound of (4),

~~~math
 \begin{aligned}
       S&\ge S_{N_0}(\beta)\ge V_{N_0}(P)-o(Y)
        \\ &\ge nH+E_P(n)+U_n(P)-o(Y).
 \end{aligned}
~~~

Indeed the $O_q(d)$ omitted shifts change the excess by $O_q(d)E_P(n)/n=o(d)$ by concavity, and the radial sum changes by at most $(d/2)\ln(n/N_0)$. Combining with (9),

~~~math
            S_n(\eta)\le S-\tfrac{p-1}{4}Y+o(Y).
~~~

This contradicts (1) since $d=o(Y)$. It proves (2) for all fixed powers, including the two smallest possible fiber sizes.

## Simultaneous injectivity at the lower height scale

**Corollary.** Under the theorem's assumptions, if in addition

~~~math
               H=O\left(\left(\frac{\ln\ln(5d)}{\ln(2d)}\right)^3\right),
~~~

then eventually $\mathbb Q(\beta^q)=\mathbb Q(\beta)$ **simultaneously for every positive integer** $q$. The same conclusion holds whenever the number of roots of unity in $\mathbb Q(\beta)$ stays bounded.

Indeed the [abelian subfield bound (1)](abelian-subfields-and-the-relations-at-all-later-powers.md#the-height-estimate) bounds the degree of every cyclotomic field inside $\mathbb Q(\beta)$ under the displayed estimate. Hence the orders of its roots of unity are bounded. For every $q$, the [cyclotomic containment](../2026-12-18/a-divisor-list-for-all-powers-of-small-log-measure.md#exact-factorization-of-a-stride) and exponent gcd one show that $\mathbb Q(\beta)/\mathbb Q(\beta^q)$ is Galois. If the degree drops, some nonidentity automorphism therefore sends $\beta$ to $\xi\beta$ for a root of unity $\xi\ne1$ in $\mathbb Q(\beta)$. Its order would be a bounded exponent with a degree drop, contrary to (2).

In particular the simultaneous conclusion holds at exact native minima of rate $S/n=O((\ln\ln n/\ln n)^3)$ whenever $d\ln(2n)=o(S)$, since $d\le n$ and $H\le S/n$. For selected first crossings it holds whenever $\ln v_k=O(k^{1/3}\ln k)$, by the same comparison using $H\le(\ln2)/k$.

Without a bound on the roots of unity, (2) permits a least colliding exponent tending to infinity. The argument does not establish positive uniform binary growth.
