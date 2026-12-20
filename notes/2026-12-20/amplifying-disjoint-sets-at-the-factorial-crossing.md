# Amplifying disjoint sets at the factorial crossing

## The gain and its dependence on the degree

Let $p$ be an $n$-bit prime and $x$ of order at least $n$ modulo $p$. Put $m=\lfloor n/2\rfloor$. Let $A_j$ count ordered pairs of lists of $j$ positions in $[0,m)$, with repetitions allowed, whose sums of the corresponding powers of $x$ agree. Write

~~~math
  M_j=A_j/m^{2j},\qquad
  q=\min\{j\ge1:(2j)^{2j}M_j\ge(2j)!\},\qquad r=q/m,\qquad
  L=\ln(1/r).
~~~

For a subset $J$ of the $m$ positions let $R_J(z)$ be the [Bessel correction (5)](the-bessel-contribution-to-the-drop-at-the-factorial-crossing.md#removing-all-opposite-pairs),

~~~math
 R_J(z)=\sum_{\substack{b\in\mathbb Z^J,\ \sum b_i=0
                           \\ \sum b_i x^i=0\bmod p}}
                \prod_{i\in J}\frac{I_{|b_i|}(2\sqrt z)}{I_0(2\sqrt z)},
 \qquad
 I_j(2\sqrt z)=\sum_{k\ge0}\frac{z^{k+j/2}}{k!(k+j)!}.
~~~

We write $R_m$ for the full set. The empty return contributes one. We will use only coefficients $0,1,-1$.

Retain inputs with $M_{m4^{\lfloor\sqrt m\rfloor}}\ge2^{-m/2}$. Let $P$ be the minimal polynomial of the [unit recovered by this test](an-integer-in-two-consecutive-return-counts-at-square-root-log-time.md#numerical-rigidity-at-every-prime), with degree $d$ and log measure $H$. Write $P(X)=P_0(X^u)$ with $u$ maximal, and set

~~~math
       d_0=d/u,\qquad
       D=\frac{d_0\ln d_0-\ln|\mathop{\mathrm{disc}}P_0|}{2}.
~~~

**Theorem.** Along every retained sequence with $n\to\infty$ and $r\to0$, for fixed $0\lt\delta\le1$, $a\ge1$, $c>0$, uniformly in $|J|\ge\delta m$ and $z\ge c^2r^{2a}$,

~~~math
    \boxed{\displaystyle
       \ln R_J(z)\ge q\exp\big(-(2a-1)D-O_{a,c,\delta}(D/L)\big).}     \tag{1}
~~~

In particular this applies at both [centers](the-variance-gain-in-the-bessel-correction-at-the-factorial-crossing.md#the-two-centers) $z=r^2e^t$, with $t=\lambda=\ln(M_{q-1}/M_q)$ or $t=\lambda_0$ solving $t=r^{-1}\ln I_0(2r e^{t/2})$. In the full interval we obtain the sharper bound, uniformly for $z\ge r^2$,

~~~math
    \boxed{\displaystyle
              \ln R_m(z)\ge q\exp(-D-o(D/L)).}                        \tag{2}
~~~

For a second conclusion, sample a uniform pair counted by $A_q$. Call a position single if it occurs exactly once across both lists. We can specify an integer $h\le (1+O(1/L))D/L$ and a partition into blocks and unused sites before this sampling. Let $T$ count the blocks in which one can choose $h$ single positions from each side so that the two sums agree. There is an absolute $C>0$ such that for $s=q\exp(-D-CD/L)$,

~~~math
                 \boxed{\displaystyle
                     \mathbb E T\ge s,\qquad
                  \Pr(T\le s)\le e^{-s}\quad(s\ge1).}                \tag{3}
~~~

In particular every counted block supplies a separate choice whether to swap the two sublists. The same choices give at least $2^T$ valid [two-colourings](two-colours-for-an-equal-sum-and-doubling-the-interval.md#an-equivalent-question-without-a-crossing). Common positions of the original two lists are unnecessary for these choices.

## A finite test using one block

The following construction uses only the prime cycle. One may try any stride $u\ge1$. For positive $h$ put $v=\lceil h/r\rceil$. Take two independent fair subsets of the $v$ positions $0,u,\ldots,(v-1)u$, where fair means independent unbiased inclusion of each position. Let $e^{-C_v}$ be the probability they have the same sum of powers and the same cardinality. For fixed $0\lt\delta\le1$ take

~~~math
       K=10+\ln(1/\delta),\qquad
            C_v\le h(L-K),\qquad uv\le\delta m/8.                     \tag{4}
~~~

In the next two sections we assume (4) and $r$ sufficiently small in terms of $\delta$. We will prove that the stated stride passes (4) at the required size.

Divide each residue class modulo $u$ in $[0,m)$ into consecutive blocks of $v$ sites in that class, leaving fewer than $v$ sites unused in each class. The number $B$ of blocks is comparable to $m/v\asymp q/h$. For $|J|\ge\delta m$, at least $\delta m/(4v)$ blocks have at least $\delta v/2$ sites in $J$. Indeed the unused positions and the smaller intersections together cover at most $\delta m/8+\delta m/2$ positions of $J$.

On any such block take **any** set of $w\ge\delta v/2$ sites. The collision probability for the sum and size on these sites is at least $e^{-C_v}$. Translation of the original block multiplies all sums by a nonzero scalar. Restoring any deleted sites convolves the law on the product of the prime cycle and the integers by a probability measure and can only decrease its squared two-norm.

Let $D_h(w)$ be the fraction of ordered pairs of disjoint $h$-sets in these sites whose sums agree. The [negative spectrum at even distances](../2026-12-16/packing-balanced-collisions-of-one-prescribed-sparse-arity.md#the-negative-spectrum-at-sparse-even-distances) gives

~~~math
          4^{-h}\binom{2h}h D_h(w)
                    \ge e^{-C_v}-(76h/w)^h\ge\tfrac12 e^{-C_v}.       \tag{5}
~~~

Indeed colour the binary cube by the sum and cardinality. Flipping $2h$ random distinct bits preserves the cardinality with probability $4^{-h}\binom{2h}h$. Conditional on that event, the sets removed and added have the required uniform law. The constant component of each colour indicator contributes the square of its mean to the probability of preserving the colour, and the negative spectrum costs at most $(76h/w)^h$ in total. For the last inequality use $76h/w\le152r/\delta$ and (4).

Consequently there are at least

~~~math
      F_w=\tfrac12 e^{-C_v}\frac{w!}{(w-2h)!(h!)^2}                  \tag{6}
~~~

such ordered pairs. In particular $F_w r^{2h}\ge\exp(-C_v-O_\delta(h))$ by $w\ge\delta h/(2r)$.

## Independent choices in the Bessel sum

Put $b(z)=I_1(2\sqrt z)/I_0(2\sqrt z)$. This is increasing for $z>0$. Indeed for $t=2\sqrt z$ the series for $I_0(t)$ is the circle average of $e^{t\cos\theta}$ by expanding the two exponentials in $e^{\pm\mathrm i\theta}$. Its logarithmic derivative is $I_1(t)/I_0(t)$ and the next derivative is the variance of $\cos\theta$ under the tilted law. Also $b(z)\ge\sqrt z e^{-z}$ by the two series.

On each of the large intersections choose either zero or one of the pairs in (6), using opposite signs on the two sets. The resulting integer vector determines the choices by restriction to the blocks. Its weight factors, so for $z\ge c^2r^{2a}$ we have

~~~math
  \begin{aligned}
   \ln R_J(z)&\ge\sum_{\text{large intersections}}\ln(1+F_w b(z)^{2h})

       \\ &\ge q\exp\big(-C_v-2(a-1)hL-O_{a,c,\delta}(h)\big).
  \end{aligned}                                                       \tag{7}
~~~

Here $\ln(1+y)\ge\tfrac12\min(1,y)$ for $y\ge0$ and the factor $1/h$ from counting blocks is absorbed into the error.

Without deletions we can keep the terms of order $h$. For $w=v$ we have $\ln(v!/(v-2h)!)=2h\ln v+O(rh)$, and $vr\ge h$. At $z\ge r^2$, Stirling's formula gives

~~~math
  \boxed{\displaystyle
    \ln R_m(z)\ge B\ln\left(1+
       \exp\big(2h-C_v-O(rh+\ln(2h))\big)\right).}                   \tag{8}
~~~

Thus the actual collision probability in (4) can be used in place of any discriminant estimate.

## Inserting smaller equalities at the exact crossing

Use the full set and (4) with $\delta=1$. The choice of $h$ below has $uv=o(m)$, giving $Bh\sim q$ and $h=o(q)$. We assume these two conditions here. The insertion below adapts the [counting argument for fresh opposite pairs](../2026-12-19/one-step-loss-of-the-signed-walk-and-uniform-binary-growth.md#inserting-fresh-pairs) to inserted equalities with no repeated positions.

For any pair of lists of length at most $q$, at least $3B/4$ blocks contain at most $16h$ slots across the two lists, by their total length. In any of those blocks at least $v/2$ sites are unused since $r\to0$. By (6) we can insert a pair of equal-sum $h$-sets using only unused positions, in at least $F$ ways per block, with

~~~math
                         F r^{2h}\ge e^{-C_v-O(h)}.                   \tag{9}
~~~

Take the lower bound in (6) with $w=\lceil v/2\rceil$. The inserted sites are single in the output. The number of slots in a chosen block after insertion is at most $18h$, so for a known block the inserted slots can be specified in at most $2^{18h}$ ways.

First insert in one block into a pair counted by $A_{q-h}$. Once its two sets are chosen, there are $(q!/(q-h)!)^2$ ways to place the new entries in the ordered lists while preserving all old relative orders. In the output the chosen block must be among the $T$ successful blocks. Deleting the inserted slots recovers the input. As $A_q\le m^{2h} A_{q-h}$ by the moment formula for $M_j$, we obtain

~~~math
       \mathbb E T\ge
       \frac{A_{q-h}}{A_q}\frac{3B}{4} F
              \left(\frac{q!}{(q-h)!}\right)^2 2^{-18h}
                    \ge B\exp(-C_v-O(h)).                            \tag{10}
~~~

For the lower tail start at length $q$ with $T\le j$ for a positive integer $j\le B/8$. Choose $j$ of the lightly occupied blocks that are unsuccessful. There are at least $\lfloor B/2\rfloor$ eligible blocks. Insert a pair of sets separately in each chosen block. In the output of length $q+jh$ the count of successful blocks is at most $2j$, as no other block changes. Thus there are at most $\binom{2j}j 2^{18hj}$ preimages including the insertion data. On the other hand, the number of ways to place the new entries in the two lists is $((q+jh)!/q!)^2$. Using $A_{q+jh}\le m^{2jh}A_q$ gives

~~~math
       \Pr(T\le j)\le
        \frac{\binom{2j}j\,2^{18hj}}
             {\binom{\lfloor B/2\rfloor}j(F r^{2h})^j}
         \le\left(\frac jB\exp(C_v+O(h))\right)^j.                   \tag{11}
~~~

In particular we may take $s=q\exp(-C_v-C'h)$ for a sufficiently large absolute $C'$ in (3). For $s\ge1$ take $j=\lceil s\rceil$ in (11), increasing $C'$ so $j\le B/8$ and the base is at most $e^{-1}$. These estimates use no approximation of the crossing by a nearby length.

## A block passing the finite test

On the retained sequence the [crossing estimates](from-additive-returns-to-few-conjugates-or-overlap.md#at-the-length-in-the-integer-test) give $H\to0$, $r\sim H/2$ and $d\ll\sqrt m$. The unit $\alpha$ with polynomial $P$ reduces to $x$. Its power $\alpha^u$ has minimal polynomial $P_0$ by irreducibility, log measure $H$ by the root formula and reduction $x^u$. Differentiating $P_0(X^u)$ at the roots and using the unit constant term gives
$`|\mathop{\mathrm{disc}}P|=u^d|\mathop{\mathrm{disc}}P_0|^u`$. Thus the stride divides the original discriminant deficit by $u$.

We use the [angular energy bound (1)](../2026-12-18/ordinary-binary-growth-before-the-angular-energy-can-be-cancelled.md#two-comparisons-for-the-energy) at $P_0$. With the notation there, $\rho=D/d_0+H$ and $\rho\gg H^{-1/3}\ln(1/H)$. Since $L=\ln(1/H)+O(1)$, we obtain

~~~math
                H^{-1/3}L\ll D/d_0\le\tfrac12\ln d_0.               \tag{12}
~~~

The upper bound uses the integrality of the nonzero discriminant. In particular $D>0$ eventually, $H^{-1}\ll(\ln d_0)^3$ and $d_0\to\infty$.

Choose $K$ as in (4) and put

~~~math
                  h=\left\lceil\frac{D}{L-K-4}\right\rceil,
                     \qquad v=\lceil h/r\rceil .                     \tag{13}
~~~

Then $h\sim D/L$, $v\ge d_0$ and $uv\ll d(\ln d)^4=o(m)$. Moreover
$\ln(v/d_0)\le L+\ln(D/d_0)+O(1)$, so $d_0(1+\ln(v/d_0))+\ln(v+1)=o(h)$. Indeed for $X=D/d_0\gg H^{-1/3}L$ we have $L(L+\ln X)/X=o(1)$.

Let $B_v$ have the coordinates of $1,\alpha^u,\ldots,(\alpha^u)^{v-1}$ in the power basis of $\alpha^u$ as columns, and let $G=B_vB_v^{\mathsf T}$. The reading $Y$ of a fair subset in this basis has covariance $G/4$. Adding independent uniform noise in the centered unit cube gives differential entropy equal to the discrete entropy of $Y$ since the translates have disjoint interiors. The new covariance is $G/4+I/12\le G/3$ because $G\ge I$. Gaussian maximal entropy bounds the entropy by $\tfrac12\ln\det G+O(d_0)$. Reduction cannot increase entropy, and recording the size costs at most $\ln(v+1)$. Since collision entropy is bounded above by Shannon entropy,

~~~math
  \begin{aligned}
     C_v &\le \tfrac12\ln\det G+O(d_0+\ln(v+1))

         \\ &\le vH+D+\tfrac{d_0}{2}\ln(v/d_0)+O(d_0+\ln(v+1))
          \le D+2h+o(h).
  \end{aligned} \tag{14}
~~~

For the second line multiply $B_v$ by the square Vandermonde matrix. Each resulting row at a conjugate $z$ has norm at most $\sqrt v\max(1,|z|)^{v-1}$, giving the determinant bound by Hadamard. Finally $vH=(2+o(1))h$. By (13), $D+2h+o(h)\le h(L-K)$ eventually. This proves (4).

Now $hL=D+O_\delta(D/L)$, so (7) gives (1). In (8) the $2h$ cancels the corresponding term of (14), and $\ln(2h)=o(h)$. This gives (2) since $B\sim q/h$. Equations (10) and (11) give (3) after increasing $C$.

## The adjacent return ratio

For example, if $\ln m\ge5D$ the [finite Tauberian estimate (6)](the-bessel-contribution-to-the-drop-at-the-factorial-crossing.md#the-tauberian-step-at-a-specified-coefficient) gives

~~~math
             \lambda-\lambda_0\ge\exp(-D-o(D/L)).                    \tag{15}
~~~

Indeed, with $b(t)=r^{-1}\ln I_0(2r e^{t/2})$, that estimate and the crossing coefficient give
$\lambda-b(\lambda)=q^{-1}\ln R_m(r^2 e^\lambda)+O(m^{-1/4}(\ln m)^{13/2})$.
The error is $O(e^{-1.2D})$ under the stated width bound for sufficiently large $m$. On $[0,2]$, $0\le b'\le e^2r$ by the positive series and $\lambda_0=b(\lambda_0)$. Thus $\lambda-b(\lambda)>0$ implies $\lambda-\lambda_0\ge\lambda-b(\lambda)$, proving (15).

The factor in (2) still tends to zero by (12). The construction pays a separate collision cost in every active block. A uniform positive lower bound for $q^{-1}\ln R_m(r^2e^\lambda)$ remains open.

## Where the other terms of the cube calculation occur

There is an exact exponential rate for the Walsh spectrum behind (5). Colour fair binary words on $[0,m)$ by their sum and cardinality. For each colour $y$ let $f_y$ be its indicator. Draw a random subset $S$ with law

~~~math
    \Pr(S=U)=\sum_y \widehat f_y(U)^2,\qquad
    \widehat f_y(U)=2^{-m}\sum_{b\in\{0,1\}^m}
                           f_y(b)(-1)^{\sum_{i\in U}b_i}.
~~~

This is a probability by Parseval. Put $X_i=1-2\mathbf 1_{i\in S}$. Along the same retained sequences as (1), for any fixed number of disjoint intervals $I_j$ of lengths $m_j\asymp m$, and fixed $0\le t_j\lt1/2$,

~~~math
    \boxed{\displaystyle
       \ln\Pr\big(|S\cap I_j|\le t_jm_j\ \text{for every }j\big)
                    =-2r\sum_j(1-2t_j)m_j+o(q).}                     \tag{16}
~~~

For a single interval of length $m$ the error is uniform in $0\le t\le1/2$ by monotonicity and a finite mesh, using the bound one at the right endpoint. Thus at every fixed fractional cutoff below the middle, the exponential cost decreases linearly from the full collision cost as the cutoff increases.

First, uniformly for real $|a_i|\le1$,

~~~math
                \mathbb E\exp\left(2r\sum_i a_i X_i\right)
                                             \le\exp(o(q)).           \tag{17}
~~~

Indeed choose $\xi$ uniformly modulo $p$ and $\theta$ uniform on the circle independently, and put $y_i=\theta+2\pi\xi x^i/p$. Expanding the two Walsh coefficients and imposing equal sums and cardinalities by these angles gives the law of $S$ by conditionally independent choices with inclusion probabilities $\sin^2(y_i/2)$. For a site outside $U$ the factor in the squared modulus is $|(1+e^{\mathrm i y_i})/2|^2$, and for a site in $U$ it has a minus sign inside that modulus. Thus the left side of (17) is

~~~math
    \mathbb E_{\xi,\theta}\prod_i
         \left(\cosh(2r a_i)+\cos(y_i)\sinh(2r a_i)\right)
       \le e^{O(mr^2)}\mathbb E_{\xi,\theta}
                    \exp\left(2r\sum_i a_i\cos y_i\right).
~~~

Expand the last exponential in the two signs at every position. Taking absolute values of the surviving terms bounds this integral by the one with every $a_i=1$, equal to $F(r^2)=\sum_{j\ge0} A_j r^{2j}/(j!)^2$. The [smooth rate and secant argument](the-bessel-contribution-to-the-drop-at-the-factorial-crossing.md#why-the-size-of-the-correction-matters) gives $\lambda\to0$ here since $d\ln(2m)=o(mH)$, the returns through $m$ lift, and $2q/(mH)\to1$. By positivity and the [coefficient estimate (6)](the-bessel-contribution-to-the-drop-at-the-factorial-crossing.md#the-tauberian-step-at-a-specified-coefficient),
$\ln F(r^2)\le\ln F(r^2e^\lambda)=q\lambda+o(q)=o(q)$. This proves (17). Taking $a_i=1$ on the intervals and zero elsewhere gives the upper bound in (16).

For the lower bound, let $U$ be a union of a bounded number of disjoint intervals. We have

~~~math
                \ln\Pr(S\cap U=\varnothing)=-2r|U|+o(q).             \tag{18}
~~~

The upper bound follows from (17). By the angle representation the probability is the collision probability for the sum and size on $U$. It is at least the product of these probabilities on its component intervals, by demanding the two matches separately on each. For a component of length $b\ge d$ the entropy estimate of (14) with stride one bounds the negative logarithm by $bH+O(d\ln(2m))$. For $b\lt d$ the bound $b\ln2$ suffices. Since $H\sim2r$, this proves (18).

Conditional on $S\cap U=\varnothing$, for any prescribed $V$ disjoint from $U$ and any fixed $\epsilon>0$,

~~~math
           \Pr\left(\left|\sum_{i\in V}X_i\right|\ge\epsilon m
                   \ \middle|\ S\cap U=\varnothing\right)
                          \le 2\exp(-2\epsilon q+o(q)).
~~~

Use (17) with weight one on $U$ and either sign on $V$, then divide by (18). In each $I_j$ put its first $\lceil(1-2t_j+\eta)m_j\rceil$ sites into $U$, capping at $m_j$, for a fixed $\eta>0$. Outside $U$ each remaining interval contains half its sites in $S$ up to an arbitrarily small fixed multiple of $m$, with conditional probability tending to one. Taking that multiple small compared with $\eta\min_j(m_j/m)$ ensures the inequalities in (16). Use (18) and let $\eta$ decrease to zero.

At both centers this tail also recovers the logarithmic correction up to $o(q)$. More precisely, for $z\asymp r^2$,

~~~math
   \ln R_m(z)=
    \max_{0\le k\le \lfloor m/2\rfloor}
        \left(2\sqrt z\,(m-2k)+\ln\Pr(|S|\le k)\right)
                           +O(mr^2+\ln(2m)).                         \tag{19}
~~~

Indeed the same product of hyperbolic functions with $r$ replaced by $\sqrt z$ and every $a_i=1$ is within factors $e^{\pm O(mr^2)}$ of the integrand of $F(z)$ by Taylor expansion. Also $R_m(z)=F(z)/I_0(2\sqrt z)^m$ with $m\ln I_0(2\sqrt z)=O(mr^2)$. Thus we can use $\mathbb E\exp(2\sqrt z(m-2|S|))$ in place of $R_m(z)$. Each tail gives the corresponding lower bound. For the upper bound each level through the middle costs at most the largest of these bounds and the remaining levels contribute at most one in total. The middle tail has probability at least $1/2$ since adding $\pi$ to the common angle exchanges $S$ with its complement. This proves (19).

## A limit on amplification using just the constant component

Even optimizing the block lengths and allowing arbitrary disjoint sets of sites, keeping only the constant Walsh component in (5) cannot by itself give the uniform exponent. To quantify this, take either center of (2), write $b=I_1(2\sqrt z)/I_0(2\sqrt z)\sim r$, and for any nonempty block $U$ of $v$ sites put $p_U=\Pr(S\cap U=\varnothing)$. Before subtracting the negative spectral error, the constant component in (5) supplies $p_U$ for the probability of matching colours at distance $2h$. Converting it to the weight of disjoint pairs as in (6), retaining even the reciprocal balancing probability and summing over **all** positive $h$, gives the expression

~~~math
                 Z_U=p_U\sum_{1\le h\le v/2}\binom v{2h}(2b)^{2h}.
~~~

Uniformly over families of disjoint blocks,

~~~math
                          \sum_U\ln(1+Z_U)=o(q).                      \tag{20}
~~~

In fact $\ln(1+Z_U)=o(rv)$ uniformly in a single block. When $rv\to0$, the sum of binomial terms is $O((rv)^2)$. For $rv$ bounded above and away from zero it is bounded, while $p_U\le4^{-v}\binom{2v}v=o(1)$ by the cardinality match.

For $rv\to\infty$ we need a bound uniform even on small fractions of the interval. At the retained inputs all binary collisions lift, so use the [truncated Gaussian estimate (2)](a-truncated-gaussian-bound-for-each-new-phase-and-ordinary-binary-atoms.md#a-bound-for-every-ordering-of-an-integer-list) at the unit. In increasing order of positions, every charge on $U$ is at least $H$. Indeed the squared norm of the shortest real relation with last coefficient one is the exponential of twice the charge, by least squares, taking infinity if the new column is independent. This monic polynomial is a real multiple of $P$ by the power-basis remainder identity. Its coefficient norm is at least $e^H$ by Jensen and Parseval. Equivalently, deleting earlier columns only increases the minimum. Thus even ignoring cardinalities we have
$-\ln p_U\ge v\Phi_{\pi^2}(H)\ge (2-o(1))rv$ by the [truncation error](a-truncated-gaussian-bound-for-each-new-phase-and-ordinary-binary-atoms.md#how-much-the-truncation-costs). As the binomial sum is at most $(1+2b)^v$, this proves the single-block assertion in the last range. Summing and using $\sum_U v\le m$ proves (20).

Formula (20) bounds the output of this particular counting estimate. It leaves the nonconstant Walsh terms in the actual counts unrestricted by that estimate.
