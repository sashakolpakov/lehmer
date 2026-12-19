# A long empty interval and divisible coefficients in the ordinary mask test

We bound the uncertainty $T_n$ in the [Tauberian test](a-tauberian-test-at-the-information-threshold-of-an-ordinary-random-mask.md) by a more restricted count. We can force an empty interval at the cut **and** require both half differences to vanish separately modulo a large integer in the power basis. The upper bound uses masks at a fixed multiple of the original density. We prove that the cost of imposing both restrictions can be absorbed into the uncertainty at that density.

## Bounds on the original quantities

Use the minimizing pair and maximizing density $u=u_n$ of the [finite experiment](a-tauberian-test-at-the-information-threshold-of-an-ordinary-random-mask.md#a-finite-experiment). Write $\alpha$ for a nontorsion unit preserving the entire labeled binary partition through width $2n$, $P$ for its minimal polynomial and $d$ for the degree. This lift exists for all large $n$ by the [transfer argument](a-tauberian-test-at-the-information-threshold-of-an-ordinary-random-mask.md#consistent-choices-across-widths). All masked sums can be read at $\alpha$ because every comparison between two half readings or between two totals is preserved. Put $H=\ln M(P)$ and

~~~math
              L=\ln2,\qquad R=(u\ln(1/u))^{-1/3}.
~~~

The following bounds hold with absolute constants for sufficiently small $u$. Fix a sufficiently large absolute constant $K$ and then a sufficiently small absolute $c>0$. Put

~~~math
       v=Ku,\qquad g=\lfloor c d R/v\rfloor,\qquad
                   2\le q\le\exp(cR),\quad q\in\mathbb Z .
~~~

Here $g\le n/4$. Choose independent Bernoulli masks of density $v$ on $[0,n-g)$ and $[n+g,2n)$, independently of all bits. Write $X_0,Y_0$ for the two fair binary readings, the second starting again at exponent zero, and put $Z_0=X_0+\alpha^{n+g}Y_0$. Write $\mathcal I$ for these masks. The notation $[Y_0]_q$ means the residue in $\mathbb Z[\alpha]/q\mathbb Z[\alpha]$, or the $d$ coefficients of the integer remainder modulo $P$, each reduced modulo $q$.

Then

~~~math
        \boxed{\displaystyle
         T_n\le 2\,\mathsf H(Y_0\mid Z_0,\mathcal I,[Y_0]_q).}         \tag{1}
~~~

This estimate holds for **every** allowed integer $q$. One may reveal simultaneously any list of residues of product at most $\exp(cR)$. The right side is also at least a constant times $dR$.

Here is an upper bound by linear algebra inside the remaining classes. In a realized class of $(Z_0,\mathcal I,[Y_0]_q)$ let $s$ be the affine dimension over $\mathbb Q$ of the possible $Y_0$ in the power basis. Then

~~~math
      \boxed{\displaystyle
        T_n\le 2\,\mathbb E s\ \ln(1+2n e^{-2gH/d}/q).}               \tag{2}
~~~

In particular, if uniform exponential growth fails, then $u_n\to0$ and on infinitely many widths the mean dimension must be at least

~~~math
                      c_1 n\frac{(\ln\ln n)^3}{(\ln n)^5}            \tag{3}
~~~

with an absolute $c_1>0$, simultaneously for all allowed $q$. This follows from [the forced lower bound (2)](a-tauberian-test-at-the-information-threshold-of-an-ordinary-random-mask.md#a-finite-experiment) and $\ln(1+2n)\ll\ln n$. Thus a bound $O(n/(\ln n)^5)$ on the dimension, even for just one allowed $q$ per width in the small-density case, would suffice for uniform positive growth.

In fact the dimension lower bound holds with probability tending to one over the masks and words, even after fixing a growing number of arbitrarily chosen sites. We prove this stronger version below.

## A lower bound paying for both restrictions

Let $h_j(t)$ be the mean Shannon entropy of the masked sum at density $t$ on $[0,j)$, as in the finite experiment. Write

~~~math
             T(n,t)=2 h_n(t)-h_{2n}(t).
~~~

This is nondecreasing in $t$. Indeed for fixed masks the gain in entropy from inserting a fair bit in one half is at least its gain for the total by data processing with the independent other half as noise. Couple the masks by inclusion. In particular $T_n\le T(n,v)$.

Let $D$ be the maximum size of a dissociated set of positions among the first $n$, meaning a set on which the binary readings are all distinct. We have $D/n\asymp u$ by [the density estimate (5)](a-tauberian-test-at-the-information-threshold-of-an-ordinary-random-mask.md#what-fixes-the-scale). Since $D\ge\min(d,n)$, small $u$ implies $d<n$. The upper bound in (4) of that same estimate gives

~~~math
            h_n(v)/n\le 2(D/n)(1+\ln(1+vn/D))\le Lv/4               \tag{4}
~~~

by fixing $K$ large enough. Indeed the right side before the last inequality is $O(u\ln(2+K))$ with an absolute constant.

We claim

~~~math
                  T(n,v)\ge c_2 d R                                  \tag{5}
~~~

for some absolute $c_2>0$. Take a small fixed $a>0$ and put

~~~math
            w=\left\lfloor a d\,v^{-4/3}(\ln(1/v))^{-1/3}\right\rfloor .
~~~

For every sufficiently small $v$, the [degree-uniform fourth-root bound](a-degree-uniform-fourth-root-bound-by-sorting-the-rotated-shifts.md) gives for the full binary support $Y_w$ at the unit

~~~math
       \frac1w\ln Y_w
          \gg\left(\frac{\ln(w/d)}{w/d}\right)^{3/4}
          \gg a^{-3/4}v\ln(1/v).
~~~

Choose a large absolute $B$ and then $a$ small. Every interval of $j\le w$ consecutive positions has a dissociated subset of size at least $Bvj$. Indeed division into at most $2w/j$ pieces gives $\ln Y_j/j\ge(\ln Y_w)/(2w)$. If its largest dissociated subset had size below $Bvj$, the [binary Sauer bound](what-survives-independent-hints-about-every-binary-position.md#sparse-samples-and-all-signed-relations) would give $\ln Y_j/j\le Bv\ln(\mathrm e/(Bv))$, a contradiction.

Now apply the [translated dissociated bound (4)](a-tauberian-test-at-the-information-threshold-of-an-ordinary-random-mask.md#what-fixes-the-scale) at each $j\le w$. It gives

~~~math
                   h_j(v)/j\ge Lv-2v/B\ge 3Lv/4 .
~~~

By (4) this forces $w<n$. Increments of $h_j(v)$ decrease in $j$ by the first-bit identity for masked words. Hence

~~~math
     T(n,v)
       =\sum_{i=1}^n\big((h_i-h_{i-1})-(h_{n+i}-h_{n+i-1})\big)
       \ge h_w(v)-w h_n(v)/n
       \ge wLv/2\gg dR .
~~~

Here all entropies in the sum are at density $v$, with $h_0=0$. This proves (5). It also shows $dR/v=O(n)$, so we can require $g\le n/4$.

Delete the $g$ positions on each side of the cut. Each retained position deleted costs at most $L$ in the conditional entropy, by the same insertion calculation used for monotonicity. Thus

~~~math
        T(n,v)\le 2gvL+\mathsf H(Y_0\mid Z_0,\mathcal I).
~~~

The removed factor $\alpha^g$ from the original right sum is invertible, which explains the exponent $n+g$ in $Z_0$. Revealing the residue costs at most $d\ln q$, or the sum of these costs for several residues. Take $c$ sufficiently small that $2gvL+d\ln q\le c_2dR/2$. By (5) the combined cost is at most half of $T(n,v)$. This proves (1), including its lower estimate.

## The rank bound

Consider the difference $y$ between two values of $Y_0$ in one class. If it is nonzero, $y/q$ is a nonzero algebraic integer. For each embedding sending $\alpha$ to $z$ of modulus $r$, the difference has magnitude at most $n$ if $r\le1$, using the second half. For $r>1$, use $\alpha^{n+g}y$ equal to the negative difference of the first halves. This gives magnitude at most $n r^{-2g}$ for $y$.

On the real embedding space use the maximum norm over all real or complex coordinates after multiplying each coordinate by $\max(1,r)^{2g}$. The diameter of the possible values is at most $n$. Their separation in this norm is at least $q e^{2gH/d}$ by the nonzero integer norm of $y/q$, counting both embeddings of each complex pair. The real affine span has dimension $s$ since the embedding map is invertible over the reals in power coordinates and the input columns are rational. Disjoint balls in **this span** of half the separation radius fit inside one ball of radius the diameter plus half the separation. Hence each class has size at most

~~~math
                    (1+2n e^{-2gH/d}/q)^s .
~~~

Taking mean log size proves (2).

## What has to be divisible in an ordinary signed return

There is a single integer coefficient test for the differences used in (2). Let $A,B$ be the differences of the two half words in the same order, with degrees below $n-g$. Write

~~~math
             A+X^{n+g}B=P C,\qquad C\in\mathbb Z[X] .
~~~

Divisibility holds by equality of the total at $\alpha$ and monic division. Belonging to the same residue class is equivalent to the following **consecutive** divisibilities, with missing coefficients treated as zero,

~~~math
       \boxed{\displaystyle
          q\mid [X^j]C\qquad(n-g-d\le j\lt n+g).}                       \tag{6}
~~~

For small $u$ we have $n-g>d$. Work over $\mathbb Z/q\mathbb Z$. If $B(\alpha)\in q\mathbb Z[\alpha]$, both $A$ and $B$ are multiples of $P$ modulo $q$. Their quotients have degree below $n-g-d$. Thus the indicated coefficients vanish by uniqueness of division by a monic polynomial over this ring. Conversely (6) splits $C$ modulo $q$ into a part of degree below $n-g-d$ and a multiple of $X^{n+g}$. Multiplication by $P$ gives the separate divisibilities. Over the integers the entire strip cannot vanish for two different second-half readings, by the same splitting argument.

In particular $s$ is bounded above by the dimension of the rational span of the remainders $B\bmod P$ from all signed returns on the two given masks satisfying (6), with no condition on the target. This version of the rank test needs only the masks and the polynomial.

## Typical classes and adaptive extra deletions

Suppose uniform exponential growth fails. Set $W=n(\ln\ln n)^3/(\ln n)^4$. On the subsequence in (3), after decreasing constants as needed, the following event has probability at least $1-\exp(-c_3 W^2/n)$ over the masks and sampled words, with $c_3>0$ absolute.

For **every** allowed $q$, keep the target and residue of the sampled words. Choose **any** set of up to $c_3 W/\ln\ln n$ additional positions after inspecting those words, and fix their bits at the sampled values. There are still at least $\exp(c_3W)$ distinct compatible second-half readings, of affine dimension at least $c_3 W/\ln n$. In particular the differences from the sampled words give signed returns that obey (6) and vanish also on all the additional positions.

To prove this, fix $q$ first. The mean conditional entropy in (1) is at least $c_4W$ along the subsequence. For fixed masks this entropy equals the sum of the two half entropies minus the entropy of the pair $(Z_0,[Y_0]_q)$. Inserting one position changes the first sum and the subtracted entropy each by a number between zero and $L$. Bounded differences on the mask indicators therefore gives conditional entropy at least $c_4W/2$ except with probability $\exp(-\Omega(W^2/n))$.

At fixed masks write $J(U)=-\ln\Pr(U=U_{\rm sampled})$ for the information of an outcome under those masks. The negative log conditional probability of the sampled $Y_0$ in its class is exactly

~~~math
             J(X_0)+J(Y_0)-J((Z_0,[Y_0]_q)).
~~~

Each variable inside $J$ is a sum of independent fair bits times fixed elements of an abelian group, with entropy at most $2nL$. By the [binary information tail estimate](../2026-12-17/shannon-scale-exponential-tails-for-a-fair-binary-sum.md), each information differs from its mean by at most $c_4W/12$ except with probability $\exp(-\Omega(W^2/n))$. Consequently the sampled reading has conditional probability at most $e^{-4bW}$ for $b=c_4/16$ outside this exceptional probability.

Fix the masks, target and residue. The total number of specifications of at most $h=\lfloor c_3 W/\ln\ln n\rfloor$ sites and their values is at most $\sum_{i\le h}2^i\binom{2n}i\le e^{bW}$ for small enough $c_3$, since $\ln(n/h)=O(\ln\ln n)$. For each specification leaving fewer than $e^{bW}$ readings, include its possible readings in a bad set. The union has at most $e^{2bW}$ members. The conditional probability that the sampled reading belongs to this union and has probability at most $e^{-4bW}$ is at most $e^{-2bW}$. This argument permits the chosen specification to depend on the entire sampled word.

Finally $R=O(\ln n)$ by (5) and (6) of the [density test](a-tauberian-test-at-the-information-threshold-of-an-ordinary-random-mask.md), so the number of possible $q$ is polynomial in $n$. Take the union bound and use the same packing argument as for (2) on the surviving readings. This proves the event. The allowed number of extra deletions is of order $n(\ln\ln n)^2/(\ln n)^4$.

## A covariance upper bound after the two restrictions

There is an alternative to counting the dimensions of whole classes. Let $\Sigma$ be the mean conditional covariance matrix of the integer power coordinates of $Y_0$ given $Z_0,\mathcal I,[Y_0]_q$, with eigenvalues $\lambda_i$. For every allowed $q$ and small enough $u$,

~~~math
       \boxed{\displaystyle
         T_n\le 4\sum_{i=1}^d
                      \left(\ln\frac{\sqrt{\lambda_i}}q\right)_+ .}    \tag{7}
~~~

A zero eigenvalue contributes zero. Thus **all** the directions with conditional standard deviation at most $q$ can be omitted in this bound, with $q$ as large as $\lfloor e^{cR}\rfloor$.

Indeed within each class subtract a representative of the residue and divide by $q$. Add independent noise uniform on a unit cube. The differential entropy then equals the class entropy before this operation because distinct lattice translates have disjoint interiors. Gaussian maximal entropy in each class and concavity of log determinant give, for the conditional entropy on the right of (1),

~~~math
       \mathsf H(Y_0\mid Z_0,\mathcal I,[Y_0]_q)
          \le \tfrac12\ln\det\big(2\pi\mathrm e(\Sigma/q^2+I_d/12)\big)
          \le O(d)+\sum_i\left(\ln\frac{\sqrt{\lambda_i}}q\right)_+ .
~~~

That entropy is at least $c_2dR/2$ by (5) and the absorption step. The $O(d)$ term is therefore at most half of it for small enough $u$. Apply (1).

There is also a deterministic matrix upper bound in (7). Let $M$ be multiplication by $\alpha$ in the power basis, $e$ the vector of $1$, and set

~~~math
       U=(e,Me,\ldots,M^{n-g-1}e),\qquad G=UU^{\mathsf T},
                  \qquad D=M^{n+g}.
~~~

Then

~~~math
          \Sigma\preceq\frac v4
                        (G^{-1}+D^{\mathsf T}G^{-1}D)^{-1}.           \tag{8}
~~~

To see this, center all digits at their conditional means given the entire class, extending masks by zero. The averaged covariance of the stacked centered digits is at most $(v/4)I$ by total covariance conditioned first on the masks alone. Write $y$ for the centered second reading. The centered digit vectors $a,b$ satisfy $Ua=-Dy$, $Ub=y$. Thus the stacked vector is $Fy$ plus a vector perpendicular to the image of $F$, where

~~~math
                 F=\begin{pmatrix}
                     -U^{\mathsf T}G^{-1}D
                     \\ U^{\mathsf T}G^{-1}
                   \end{pmatrix}.
~~~

Applying the left inverse $(F^{\mathsf T}F)^{-1}F^{\mathsf T}$ proves (8). This is the masked version of the [conditional carry calculation](the-entropy-of-a-return-across-a-gap.md#conditional-carries). By eigenvalue monotonicity the eigenvalues of the right side of (8) can replace those of $\Sigma$ in (7).

The division condition, long interval and covariance bound are simultaneous. The logarithmic sum from (7) would suffice if it were $O(n/(\ln n)^4)$ at the tested pairs for small $u$. No such estimate or rank upper bound excluding (3) is proved here.
