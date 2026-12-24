# The number of lists with two prescribed intersection sizes

## Two separate thresholds in the prime field

For an $n$-bit prime $p$ and $x$ of order at least $n$ modulo $p$ put

~~~math
   A=\sum_{j=0}^{n-1}\{0,x^j\},\quad S=\ln|A|,\quad s=S/n,\qquad
   D_h=((A-A)\cap x^{-h}(A-A))\setminus\{0\},\quad b_h=\ln|D_h|.
~~~

Use $0\le h,g\le n$. For an ordered list $`a=(a_1,\ldots,a_k)`$ of nonzero multipliers, with repetitions allowed, put

~~~math
 \begin{aligned}
 F_h^+(a)&=\#\{u\in D_h:a_i u\in D_h\text{ for all }i\},
 \\ F_g^-(a)&=\#\{v\in D_g:a_i^{-1}v\in D_g\text{ for all }i\}.
 \end{aligned}
~~~

For $`0\le t\le b_h`$ and $`0\le u\le b_g`$ count the lists with

~~~math
       F_h^+(a)\ge e^{b_h-t},\qquad F_g^-(a)\ge e^{b_g-u}.
~~~

Call the count $`C_k(t,u;h,g)`$. Each threshold includes the endpoint of a single nonzero witness.

Take [retained lengths and near-minimizers](counting-lists-by-the-loss-in-two-intersections.md#a-bound-at-every-intersection-size) with vanishing rate. Thus $n=2^j$, the minimum $`s_j`$ of $s$ at length $n$ satisfies $`i^3s_i\ge j^3s_j`$ for $`j<i\le2j`$, and $`s_j\to0`$, $`s\le(1+O(1/j))s_j`$. Use the lift of degree $d$ and log Mahler measure $H$. Define

~~~math
 \begin{aligned}
  X&=S-nH,\qquad R=d+\sqrt{dXs\ln(1/s)}+Xs,
  \\ E&=R+\big(\tfrac d2\ln n-X\big)_+
          +d\ln(2n/d)+d\ln\ln(3n).
 \end{aligned}
~~~

**Theorem.** For each fixed $k\ge1$, uniformly in the shifts and both thresholds,

~~~math
   \boxed{\displaystyle
       \ln C_k(t,u;h,g)=\min\{t+u,(k+1)t,(k+1)u\}+O_k(E).}           \tag{1}
~~~

For a **joint** bound on the loss, write $`N_k(T;h,g)`$ for the number of lists with $`F_h^+ F_g^-\ge e^{b_h+b_g-T}`$. For $`0\le T\le b_h+b_g`$,

~~~math
   \boxed{\displaystyle
       \ln N_k(T;h,g)=\min\{T,(k+1)b_h,(k+1)b_g\}+O_k(E).}           \tag{2}
~~~

The [retained bounds](the-affine-minimum-at-logarithmic-precision.md#the-uniform-estimate) give $H\sim s$, $d\ln n=o(S)$, $R=o(X)$ and $X=o(S)$. Hence $E=o(S)$ at **every** vanishing rate in this test. If

~~~math
                 s\sim\tfrac94(\ln\ln n/\ln n)^3 ,
~~~

then $E=o(X)$, by the [leading comparison](long-progressions-in-many-directions-in-the-original-binary-sums.md#ruling-out-a-last-nonzero-direction) giving $\ln d\sim\ln n$ and $X\sim(d/2)\ln n$. In this case the formulas resolve the counts even on the scale of the smallest $`b_h`$, since $`b_n\sim X`$.

For example with two multipliers, a forward loss at most $t$ and backward loss at most $u\ge t$ give the exponent $t+\min(u,2t)$ to this precision. The count stops increasing to first order once $u$ reaches $2t$.

The lower bound constructs the lists and nonzero witnesses in both directions. In particular the coefficient one in the [joint loss bound](counting-lists-by-the-loss-in-two-intersections.md#a-bound-at-every-intersection-size) is attained over a range of thresholds. To prove uniform growth it would suffice to force a discrepancy of size $\epsilon S$ in either direction in (1) for fixed $k,\epsilon>0$ at one exact minimizer per sufficiently late retained length with small rate. This follows from the [retained index argument](../2026-12-23/doubling-near-the-smallest-ordinary-binary-count.md#lifting-a-choice-near-the-minimum). No such discrepancy is established here.

## Embedding boxes for the lifted words

Let $\alpha$ be the lifted unit, $K=\mathbb Q(\alpha)$ and $O=\mathbb Z[\alpha]$. Its conjugates are $`\gamma_i`$ and $`r_i=\max(1,|\gamma_i|)`$, counting every complex embedding. Let $A'$ denote the ordinary binary readings at $\alpha$. The [lift and overlap estimates (6)](valuation-profiles-from-high-moments-of-sums.md#sizes-of-the-overlaps-and-of-their-repeated-sums) identify these readings, their differences, and the sets $`D_h`$ exactly under reduction. Products of two differences are identified exactly as well by the norm test. Write $`C_h'`$ for the lifted $`D_h`$.

For every signed word $f$ of length $n$, including zeros, we have

~~~math
       \sum_i\ln^+\frac{|f(\gamma_i)|}{\sqrt n\,r_i^n}
                      \ll d\ln(2n/d)+d\ln\ln(3n).                    \tag{3}
~~~

Take $\ln^+0=0$. Fold $`\gamma_i`$ to $`z_i=\gamma_i`$ inside the closed unit disk and to $`1/\overline{\gamma_i}`$ outside. Set $r=e^{-1/n}$ and let $\nu$ be the average of the Poisson densities centered at $`rz_i`$ on the unit circle of total measure one. By the [folded density estimate](../2026-12-13/a-poisson-bound-for-signed-polynomial-norms-at-a-prime-stride.md#norm-from-the-folded-conjugates) with both radial parameters $1/(2n)$,

~~~math
                    \int\nu^2\ll 1+(n/d)\ln(3n).
~~~

Indeed in that estimate the diagonal costs $O(\ln(3n))$, the discriminant has absolute value at least one and $d\le n$, $H\le1$ eventually.

Put $`f^*(z)=z^{n-1}f(1/z)`$. On the closed disk the function

~~~math
       \ln\big(1+(|f(z/r)|^2+|f^*(z/r)|^2)/n\big)
~~~

is subharmonic, and its exponential $G$ has boundary mean at most $1+2e^2$ by Parseval. Its values at $`rz_i`$ majorize twice the summands on the left of (3), using real coefficients for the reversed word. The Poisson inequality and Jensen give

~~~math
   \frac2d\sum_i\ln^+\frac{|f(\gamma_i)|}{\sqrt n\,r_i^n}
         \le\int\nu\ln G
         =\int\nu\ln(G/\nu)+\int\nu\ln\nu
         \le\ln\int G+\ln\int\nu^2 .
~~~

This proves (3) also for individual words selected after choosing the embeddings.

Write $P=nH+(d/2)\ln n$. By the [Vandermonde and packing bounds (4)–(5)](../2026-12-23/joint-readings-and-fixed-powers-at-the-leading-rate.md#covolumes-and-circle-densities),

~~~math
       S\le P-\tfrac12\ln|\mathop{\mathrm{disc}} O|
                       +O(d\ln(2n/d)).
~~~

Indeed the row volume of the powers in the embedding basis is at most $e^P$ by Hadamard, and passage from the integral power basis multiplies that volume by $`\sqrt{|\mathop{\mathrm{disc}} O|}`$. The log cost of summing absolute minors instead of their squares and attaching unit cells is $O(d\ln(2n/d))$. Consequently

~~~math
      |P-S|+\ln|\mathop{\mathrm{disc}} O|\ll E,\qquad
                         b_h=S-hH+O(E).                              \tag{4}
~~~

For the second estimate the upper bound follows from (6) of the cited overlap estimates. For the lower bound, a largest fiber on $A^2$ gives $`1+|D_h|\ge |A|^2/|A+x^h A|`$. The sum is covered by digits from zero to two in $n+h$ positions. The same volume bound costs at most $P+hH+O(d\ln(2n/d))$ in logs. This proves (4).

By (3) there is a set $B\subseteq A'$ of log size at least $S-O(E)$ in a centered box of radii $`R_i\ge\sqrt n\,r_i^n`$ with

~~~math
                       \sum_i\ln R_i=S+O(E).                         \tag{5}
~~~

Round the positive logs in (3) up to integers and keep a largest class. There are only $\exp(O(E))$ choices by counting integer vectors of bounded one-norm. Use the same radius on conjugate pairs.

We record two facts about any centered box in the embedding space with conjugate-symmetric radii whose product is $e^v$. For $v\ge0$ the number of its nonzero elements of $O$ is at most $\exp(v+O(d))$. For $v$ larger than a sufficiently large multiple of $E$ it is at least $\exp(v-O(E))$. For the upper bound divide by the radii. Distinct points have maximum-norm separation at least $e^{-v/d}$ by the integral norm, and pack in the unit ball in real dimension $d$. For the lower bound average over translates of the half-sized box modulo the lattice $O$, and subtract one point in a largest translate from all the others. Its log volume is $v+O(d)$ and the log covolume is $O(E)$ by (4). This argument allows some radii below one. In an isotropic box with $v\ge0$ the element one always belongs, so the lower bound then holds at all $v\ge0$.

## A lower bound for simultaneous witnesses

Suppose $`c_0,\ldots,c_k`$ are nonzero elements of $O$ satisfying $`|\sigma_i c_j|\le e^{v/d}`$ at every embedding, with $`0\le v\le b_h-C_k E`$ for sufficiently large $`C_k`$. Here $`\sigma_i`$ sends $\alpha$ to $`\gamma_i`$. Their reductions are nonzero since their log absolute norms are at most $`v<\ln p`$ eventually. We claim that the list of reductions of $`c_j/c_0`$, $1\le j\le k$, satisfies

~~~math
                        \ln F_h^+\ge b_h-v-O_k(E).                  \tag{6}
~~~

Take all integral scales $f\in O$ with radii

~~~math
                       R_i r_i^{-h} e^{-v/d}.
~~~

The sum of log radii is $`b_h-v+O(E)`$ by (4)–(5), so the scales have log count at least $`b_h-v-O(E)`$. For every scale choose $2(k+1)$ elements $`y_{j,l}`$ of $B$ independently, and record

~~~math
       \big(y_{j,l}-\alpha^{lh} c_j f\big)_{0\le j\le k,\ l=0,1}.
~~~

Each entry lies in the box of radii $`2R_i`$ and has at most $\exp(S+O(E))$ choices by packing. By (5) some record has at least $`\exp(b_h-v-O_k(E))`$ preimages. The scales there are distinct, since the record and the scale recover all choices. Subtract one fixed scale $`f_0`$. For every other scale the products $`c_j(f-f_0)`$ belong to $`C_h'`$ by the two differences of words. The nonzero reductions for $j=0$ are distinct and witness all the required multipliers. Taking $`C_k`$ large absorbs the deletion of one scale. This proves (6).

## Counting products and ratios of small elements

Let $`U_a`$ consist of the nonzero elements of $O$ in the isotropic box of radius $e^{a/d}$, $0\le a\le S+O(E)$. Write $`h_K(y)`$ for the log projective height of $(1,y)$ multiplied by the field degree. In particular its finite contribution is log norm of the denominator ideal in the maximal order.

We use the [ratio packing argument](one-common-center-and-the-ratios-of-a-shorter-binary-word.md#multiplicities-of-the-shorter-ratios). For any subset $`V\subset U_a`$, the number $`r_V(y)`$ of ordered ratios equal to $y$ is at most $`3^d\exp(a-h_K(y))`$, and a nonzero count implies $`h_K(y)\le a`$. In fact each denominator is in the denominator ideal in radii $`e^{a/d}/\max(1,|\sigma_i y|)`$. The norm of each nonzero difference is at least the ideal norm. The same packing applies with this extra separation. Also there are at most $\exp(2v+O(d\ln(2+v/d)))$ elements of height at most $v$ by counting the denominator ideal and then packing with the prescribed denominator.

Thus for $a,b\ge0$, $\max(a,b)\le S+O(E)$, summing over unit height intervals gives

~~~math
                 \sum_y r_{U_a}(y)r_{U_b}(y)
                                   \le e^{a+b+O(E)} .
~~~

Indeed $d\ln(2+S/d)+\ln(2+S)=O(E)$. The sum counts equal products by cross multiplication. By (4)–(5) and the isotropic box bound, $`\ln|U_a|=a+O(E)`$ even at zero. Cauchy–Schwarz therefore gives $`\ln|U_a U_b|\ge a+b-O(E)`$. Apply the same second moment bound with both sets contained in $`U_{a+b}`$ to get

~~~math
              \ln\left|\frac{U_a U_b}{U_a U_b}\right|
                                  \ge 2(a+b)-O(E).                  \tag{7}
~~~

All these products and quotients are counted exactly on reduction. Differences after cross multiplication have log absolute norm at most $2(a+b)+d\ln2=o(n)$ when nonzero.

## The two factor sizes

Interchange the shifts and invert the list if necessary, so $t\le u$. The desired main term in (1) is $t+\min(u,kt)$. Allow a margin $`D=C_k E`$ in each budget, large enough for (6) in both directions. If $t\le D$, the all-ones list suffices for the lower estimate. Otherwise set

~~~math
        t'=t-D,\qquad u'=\min(u-D,kt').
~~~

Then $t'\le u'\le kt'$ and the main term has fallen by $`O_k(E)`$. Choose $a,b\ge0$ with

~~~math
                        a+b=t',\qquad ka+b=u' .
~~~

For $k=1$ take $a=0$. Choose $`z_0,\ldots,z_k\in U_a`$ and $`w_0,w_1\in U_b`$. Use the two lists of integral elements

~~~math
 \begin{aligned}
    c_0&=w_0 z_0,& c_i&=w_1 z_i\quad (1\le i\le k),
    \\ e_0&=w_1\prod_{j\ne0} z_j,&
    e_i&=w_0\prod_{j\ne i} z_j\quad (1\le i\le k).
 \end{aligned}
~~~

All products $`c_i e_i`$ are equal. Hence the two lists of ratios to entry zero are inverse coordinate by coordinate. Their box costs are at most $t'$ and $u'$, respectively. Apply (6) with shifts $h$ and $g$ to obtain both prescribed witness counts.

The first ratio $`c_1/c_0`$ has at least $\exp(2t'-O(E))$ distinct choices by (7). For each such choice retain a single representation and vary $`z_2,\ldots,z_k`$ independently. Each coordinate determines its own $`z_i`$ once the first representation is fixed. We obtain

~~~math
          \ln C_k(t,u;h,g)\ge 2t'+(k-1)a-O_k(E)
                                    =t'+u'-O_k(E).
~~~

This gives the lower bound, including the transition $u=kt$.

## Heights of the lists giving intersections

Take a counted list and lift each $`a_i`$ to $`\beta_i`$ as the ratio of the two lifted differences from a common forward witness, putting $`\beta_0=1`$. The backward list lifts to $`\beta_i^{-1}`$ and both are independent of the witnesses by the product norm test. Write $`\mathcal H_+`$ for the unnormalized projective height of the forward list including entry zero, and $`\mathcal H_-`$ for that of its inverse. We claim

~~~math
        \mathcal H_+\le b_h-\ln F_h^++O_k(E),\qquad
        \mathcal H_-\le b_g-\ln F_g^-+O_k(E).                         \tag{8}
~~~

For the first inequality take the [two-copy metric and lattice bound (5)–(6)](counting-lists-by-the-loss-in-two-intersections.md#the-metric-for-two-copies-of-a-word). On $`I=\{z\in O:\beta_i z\in O\text{ for all }i\}`$ use the squared norm

~~~math
                         \sum_{i=0}^k\|\beta_i z\|_{Q_h}^2 .
~~~

Its log covolume is at least $`-b_h+\mathcal H_+-O(R)`$. Indeed the index in $O$ supplies the finite contribution by the [common graph argument](simultaneous-forward-and-inverse-intersections.md#a-common-graph-for-each-direction). In coordinates orthonormal for $`Q_h`$, put all multiplication matrices in simultaneous upper triangular form with a unitary change of basis. In their vertical stack select one row per diagonal index attaining the maximum absolute diagonal entry. The resulting triangular minor supplies the archimedean contribution. The graph is invariant under simultaneous multiplication by $\alpha$ on $k+1$ copies, so the log exterior bound in the cited proof becomes $`O_k(s)`$. Every witness lies in a ball of radius $`O_k(\sqrt d)`$. Thus the same proof of (6) gives

~~~math
                \ln F_h^+\le(b_h-\mathcal H_+)_++O_k(R).
~~~

If the positive part is active this proves the first assertion of (8).

Even for just one witness we may represent the projective list by $k+1$ elements of $`C_h'`$. Each has a signed word at shift zero and another after multiplication by $\alpha^h$. In a contracting or neutral embedding use the first word. In an expanding embedding divide the second by the corresponding power. By (3), the sum over embeddings of the maximum log modulus is at most $`(n-h)H+(d/2)\ln n+O_k(E)=b_h+O_k(E)`$. Indeed summing the positive excesses for the two words of every entry bounds the excess of the maximum. The finite contributions on these integral coordinates are nonpositive. This proves $`\mathcal H_+\le b_h+O_k(E)`$, which covers the remaining case $`\ln F_h^+=O_k(R)`$. The backward proof is identical with $g$ and the inverse list.

## Counting the projective points

For completeness the number of lists with $`\mathcal H_+\le v`$ is at most

~~~math
                  \exp\big((k+1)v+O_k(d\ln(2+v/d))\big).
~~~

Indeed choose the common denominator ideal of log norm $l\le v$. There are at most $\exp(v+O(d\ln(2+v/d)))$ choices by the Dedekind zeta bound at $1+d/v$, or one ideal if $v=0$. Round the nonnegative archimedean maxima of the logs up to integers, of sum at most $v-l+d$. Recording these costs $O(d\ln(2+v/d))$ nats. Each entry is in the inverse ideal, so its nonzero differences have absolute norm at least $e^{-l}$. Packing in the rounded box costs at most $v+O(d)$ nats per entry. The same count holds for the inverse.

The number with $`\mathcal H_++\mathcal H_-\le w`$ is at most

~~~math
                       \exp\big(w+O_k(d\ln(2+w/d))\big).
~~~

Use the [valuation level sets](simultaneous-forward-and-inverse-intersections.md#counting-valuations-in-both-directions). For each prime ideal, encode its positive and negative valuation levels by the subsets of coordinates attaining each level. Since entry zero is one, the total number of levels is the range of valuations. This gives at most $2(2^k-1)$ ideals with product of norms at most $e^w$. The same zeta bound charges $w$ only once. The sum of the absolute logs over the embeddings of each coordinate is at most $w$, so rounding and packing units costs $`O_k(d\ln(2+w/d))`$ more nats.

Apply these three bounds to (8). This proves the upper half of (1). For (2) the upper bound follows directly by adding (8) and also using the individual bounds at $`t=b_h`$, $`u=b_g`$. For the lower bound set $`T'=\min(T,(k+1)b_h,(k+1)b_g)`$. Split $T'$ into two nonnegative parts $t,u$ bounded by $`b_h,b_g`$ respectively, each at least $T'/(k+1)$. This is possible by first assigning these minima and using $`T'\le b_h+b_g`$ for the remainder. Formula (1) then gives (2).
