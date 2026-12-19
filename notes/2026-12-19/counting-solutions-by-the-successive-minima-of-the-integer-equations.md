# Counting solutions by the successive minima of the integer equations

How many solutions of a large integer matrix can one see in a binary sumset? For a rank-one kernel with primitive integer direction $v$, the cost is $`d\ln\|v\|`$ until the log count reaches zero. In larger kernels each successive minimum pays this cost separately, with its own cutoff. The integer lattice used in the test comes from the **equations alone**. This works also when every input must give equal contributions on many systems of residue classes.

## A finite test

Suppose uniform exponential growth fails. Take the [selected near-minima](all-short-strides-at-one-near-minimum-in-the-original-prime.md#the-finite-conclusion) at primes $p$ of bit length $n=2^j$ and multipliers $y$ of order at least $n$. Let $B$ be the binary sums on the first $n$ powers starting with one, and put

~~~math
      S=\ln|B|,\qquad Q=2S-\ln|B+y^n B|,\qquad
                \rho=S/n,\qquad T=\ln(1/\rho).
~~~

Here $T\to\infty$. One integer $d$, the degree of the unit lifting $y$, works in all the estimates below. It satisfies

~~~math
                 Q/\ln n\ll d\ll Q\rho^{1/3}/T .
~~~

A recipe using only ordinary sumsets to measure the term involving $d$ is given below.

Choose any finite family of moduli greater than one with least common multiple $L$, allowing the empty family with $L=1$. Write $u$ for one plus the sum of $\varphi(l)$ over the distinct divisors $l>1$ of members of this family. Assume $\ln L=o(T)$. Let $\mathcal C$ consist of the distinct sums

~~~math
            \sum_{i=0}^{n-1} b_i y^i,\qquad b_i\in\{-1,0,1\},
~~~

for which the partial sums on the residue classes of positions are equal at every specified modulus. In the empty case $\mathcal C=B-B$. Set

~~~math
                   K=\ln|\mathcal C|,\qquad
             \Delta=u(d+QT\rho^{2/5}).
~~~

We have $K=S+O(Q)$ by the [ordinary balance theorem (1)](a-power-saving-for-ordinary-binary-words-on-rotated-polynomials.md#the-ordinary-binary-result).

Allow any integer matrix $A$ with $r\ge1$ columns, any number of rows and maximum row sum of absolute values $H_A$, with

~~~math
                           d\ln(2+H_A)\le n/4.
~~~

Let $k=\dim_{\mathbb Q}\ker A$ and let $\lambda_i$ for $1\le i\le k$ be the Euclidean successive minima of

~~~math
                    \Gamma=\{v\in\mathbb Z^r:Av=0\}.
~~~

Thus $\lambda_i$ is the smallest radius containing $i$ linearly independent vectors of $\Gamma$. Put

~~~math
      J(A)=\sum_{i=1}^k (K-d\ln\lambda_i)_+,\qquad
                E_r=r(\Delta+d\ln(2r)).
~~~

**Theorem 1.** Write $X=\mathcal C$ or, when the family is empty, take also $X=B$. Use $A$ modulo $p$. Then

~~~math
 \boxed{\begin{aligned}
  \ln\#\{x\in(X-X)^r:Ax=0\} &=J(A)+O(E_r),
  \\ \ln\max_z\#\{x\in X^r:Ax=z\}&=J(A)+O(E_r),
                     \\ \ln|A X^r|&=rK-J(A)+O(E_r).
 \end{aligned}}                                                       \tag{1}
~~~

The first formula holds also for $x\in\mathcal C^r$. All counts are of distinct values, ignoring multiplicities of digit representations. The error is $o(Q)$ for $r\le\rho^{-1/4}$, even after all the directions have been counted. With $X=B$ one can use $S$ in place of $K$ throughout.

For example, given a primitive integer vector $v$ with $`d\ln(2+2\|v\|_\infty)\le n/4`$, there are translations $z_i$ for which the largest possible log size of a set $Y$ satisfying

~~~math
                       z_i+v_i\cdot Y\subset X\qquad(1\le i\le r)
~~~

is $`(K-d\ln\|v\|_\infty)_++O(E_r)`$. Indeed choose a nonzero entry of $v$ and impose the equations of proportionality using that entry. A fiber is an affine line intersected with $X^r$, and the difference between the two log norms costs at most $(d/2)\ln r$.

## Reading the slope in the same prime cycle

Write $bB$ for the sum of $b$ independently chosen copies of $B$. For positive integers $b$ with $d\ln b\le n/3$ the [binary volume estimate (3)](a-power-saving-for-ordinary-binary-words-on-rotated-polynomials.md#binary-support-and-the-volume-of-the-projection) gives

~~~math
            \ln|bB|=S+d\ln b+O(d+QT\rho^{2/5}).                      \tag{2}
~~~

Indeed this is the digit interval from zero through $b$. Two such evaluations agree modulo $p$ exactly when they agree at the lifting unit $\beta$, since the log of any nonzero norm of a difference is at most $d\ln(2bn)+n\ln M(\beta)<\ln p$. Here $d\ln n=o(S)$, $n\ln M(\beta)\sim S$ and $S=o(n)$. The parameters at $y$ and at the exact minimum are asymptotic, so the error estimate there applies with absolute constants. In particular

~~~math
             \tfrac13 d\ln 2\le \ln(|B+B|/|B|)
                                  \ll d+QT\rho^{2/5}.                 \tag{3}
~~~

For the lower bound, $3B$ contains $2^d$ disjoint translates of the scalar double of $B$, by inserting bits in the first $d$ places and reducing in the power basis modulo two. Use [the elementary tripling inequality following (4)](one-sumset-doubling-at-the-near-maximal-minimum.md#log-doubling-and-the-degree).

To dispense with $d$ in the test, take

~~~math
        b_*=\min\{b\ge2:\ln|bB|\ge 3S\},\qquad
                       \widehat d=2S/\ln b_*.
~~~

By (2) the crossing occurs by $\lceil\exp(3S/d)\rceil$, well inside the lifting range. Applying (2) at $`b_*`$ and $`b_*-1`$ gives

~~~math
         d\ln b_*=2S+O(d+QT\rho^{2/5}).
~~~

Thus (1) holds for all matrices with $`H_A\le b_*`$ on replacing $d$ by $\widehat d$ in $J(A)$. Indeed if either positive part survives, $`\ln\lambda_i\le\ln b_*`$ eventually since $K\sim S$. This makes the change per direction $O(\Delta)$.

## A lattice for the balanced values

Write $P$ for the minimal polynomial of $\beta$. As in [the balance argument](a-power-saving-for-ordinary-binary-words-on-rotated-polynomials.md#return-to-all-prescribed-moduli), let $D$ be the product of the monic rotations of $P$ by roots of the indicated nontrivial orders, and $F=PD$, of degree $g=ud$. Use

~~~math
         \mathcal O=\mathbb Z[Z]/(F),\qquad
         \Lambda=\ker\big(\mathcal O\to\mathbb Z[Z]/(D)\big).
~~~

The latter group is a free rank-$`d`$ lattice, with basis $Z^iD$ for $0\le i<d$. Evaluation at $\beta$ is injective on it by coprimality. Multiplication by $Z$ is an automorphism denoted by $U$ and its restriction to the rational span of $\Lambda$ is irreducible.

Every member of $\mathcal C$ has a unique lift to $\Lambda$ obtained as the remainder modulo $F$ of any balanced representative. The same holds for sums and differences using a bounded number of representatives. If a row of $A$ vanishes in the prime field on such an input, the corresponding sum of lifts vanishes. Indeed evaluation at $\beta$ gives zero by the norm test with log bound $d\ln(8n(2+H_A))+n\ln M(\beta)<\ln p$. Injectivity on $\Lambda$ finishes the argument. The same comparison gives both directions of equality for the images. When $D=1$ the whole construction applies to ordinary signed or binary inputs as well.

For a polynomial $G$ equal to $F$ or $D$ let $V_w(G)$ denote the log volume in the power basis of the image of the real cube $[-1/2,1/2]^w$ under taking remainders. Put $V_w(1)=0$. The Jacobian on the orthogonal complement of the kernel is the shift covolume by [complementary minors (5)](lifting-masks-at-the-actual-log-support.md#a-metric-for-the-entire-word). Hence the [binary support formula (3)](a-power-saving-for-ordinary-binary-words-on-rotated-polynomials.md#binary-support-and-the-volume-of-the-projection) and its application to one largest fiber give

~~~math
                    K=V_n(F)-V_n(D)+O(\Delta).                       \tag{4}
~~~

In particular there is a set $Y\subseteq\mathcal C$ containing zero with $Y-Y\subseteq\mathcal C$ and log size $K+O(\Delta)$. Use the binary lifts in one largest fiber after subtracting a fixed member. For $X=B$ we can instead use $Y=B$ and have $\ln|Y|=K+O(\Delta)$ by (2).

### Ball counts in a space of dimension $d$

Give $\mathcal O$ the [Lewis metric](lifting-masks-at-the-actual-log-support.md#a-metric-for-the-entire-word) at width $w$ for $n\le w\le n+2d$, and give $\Lambda$ the restricted metric. Denote the latter norm by $`\|\cdot\|_w`$ and minus log covolume by $H_w$. Both the identity and $U$ are contractions from $w$ to $w+1$. A signed input at width $n$ belongs to the ball of radius $\sqrt g$ throughout. We have

~~~math
                         H_{n+2d}\le K+O(\Delta).                     \tag{5}
~~~

In fact minus log covolume of $\mathcal O$ is at most $V_w(F)$ by [the zonotope bound (7)](lifting-masks-at-the-actual-log-support.md#a-metric-for-the-entire-word). In the quotient metric, minus log covolume of $\mathbb Z[Z]/(D)$ is at least $V_w(D)-O(g)$. Its projected cube lies in a ball of radius $\sqrt g$ by least squares and quotient contraction, of volume at most $\exp(O(g))$ even in lower dimension by integrating the standard Gaussian. Subtract by orthogonal volume disintegration. Now $V_w(D)\ge V_n(D)$ and $V_w(F)\le V_n(F)+O(\Delta)$. The latter follows from (3) of the binary support formula at both widths and the cost of at most $2d$ new digits. Indeed that proof applies with the same two short widths and the same minimum at $n$ to exclude an extra factor. Only the prefix rounding interval is extended. This gives (5) by (4).

For $a>0$ let $M_w(a)$ be the maximum of minus log covolume over sublattices of $\Lambda$ in the norm $`a\|\cdot\|_w`$, including the zero lattice. Then

~~~math
              M_w(a)\le (H_{w+d}-d\ln a)_+
                          \qquad(n\le w\le n+d).                      \tag{6}
~~~

Indeed by the [two contractions argument](lifting-masks-at-the-actual-log-support.md#growth-of-the-ranks) the maximizer of greatest rank at the next width contains both the present one and its multiple by $U$. Scaling every norm by the same $a$ preserves both contractions. A nonzero proper rational span must gain rank by irreducibility. If the first maximizer is nonzero, after $d$ steps it is the full lattice by saturation. The objective cannot decrease.

The [lattice ball estimate (2)](linear-equations-on-several-binary-words.md#counting-in-balls) gives, for each fixed $C\ge1$,

~~~math
         \ln\#\{z\in\Lambda:a\|z\|_w\le C\sqrt g\}
                                      \le M_w(a)+O_C(g).
~~~

One can apply the estimate in ambient dimension $g$. Taking $w=n$ and $a=1$ and using the $\exp K$ signed lifts shows $H_{n+d}\ge K-O(g)$ by (6), since $K\sim S\gg g$ with $g=o(S)$. Therefore in the single norm $`\|\cdot\|=\|\cdot\|_{n+d}`$ we have

~~~math
 \begin{aligned}
            H_{n+d}&=K+O(\Delta),
 \\ \ln\#\{z\in\Lambda:a\|z\|\le C\sqrt g\}
                  &\le (K-d\ln a)_++O_C(\Delta).
 \end{aligned}                                                       \tag{7}
~~~

Both estimates use (5) and monotonicity. The second holds at all scales simultaneously, including those for which the positive part vanishes.

## The successive minima in the kernel

Use the orthogonal product metric on $\Lambda^r$. The lattice of solutions is $\Gamma\otimes_{\mathbb Z}\Lambda$, by expanding in a basis of $\Lambda$. We claim that for any fixed $C\ge1$,

~~~math
   \ln\#\{x\in\Gamma\otimes\Lambda:\|x\|\le C\sqrt{rg}\}
                                      =J(A)+O_C(E_r).               \tag{8}
~~~

The case $k=0$ is immediate. Choose $v_i$ successively of shortest Euclidean length in $\Gamma$ outside the preceding real span. These have lengths $\lambda_i$. Choose an integral basis $b_i$ of $\Gamma$ adapted to this flag, meaning each initial segment generates the lattice in its span. Each successive intersection with the flag is primitive, so these choices exist by extension of a basis. If $h_i$ are the orthogonal lengths of this basis, then $h_i\le\lambda_i$ by projecting $v_i$.

We will use

~~~math
                 \sum_{i=1}^k\ln(\lambda_i/h_i)\ll k\ln(2k).          \tag{9}
~~~

For a direct proof count lattice points in a ball of large radius $R$. At each step refine residue classes modulo $2^j\Gamma$ to classes modulo $2^{j+1}\Gamma$, starting at $j=0$. Inside one old class all differences divided by $2^j$ lie in the lattice in a ball of radius $2R/2^j$. Their span has dimension at most the number of $\lambda_i\le2R/2^j$. Hence the number of new classes is at most two to this dimension, by reducing the lattice in the span modulo two.

Multiplication bounds the count by $\prod_i(4R/\lambda_i)$ for $R\ge\lambda_k$. Divide by $R^k$ and take the limit, which is the unit ball volume divided by $\prod_i h_i$ by tiling with fundamental cells. The unit ball contains a cube of side $2/\sqrt{k}$. This gives (9).

Write $x=\sum_i b_i\otimes z_i$ with $z_i\in\Lambda$. Choose $z_i$ in descending order of $i$. Conditional on the later choices, projecting to the $`i`$th orthogonal direction gives a fixed translate of $h_i z_i$. Differences of any two available choices thus satisfy

~~~math
                       (h_i/\sqrt r)\|z_i-z_i'\|\le 2C\sqrt g .
~~~

By (7) the log number of choices at this step is at most $(K-d\ln h_i)_++O_C(\Delta+d\ln(2r))$. Sum and use (9) for the upper bound in (8).

Conversely take the first $l$ basis elements, where $l$ counts the strictly positive terms of $J(A)$. The lattice they generate tensored with $\Lambda$ has minus log covolume

~~~math
           l H_{n+d}-d\sum_{i=1}^l\ln h_i
                                      \ge J(A)-O(r\Delta)
~~~

by orthogonalizing in the first factor. Its rank is $ld\le rg$. Some translate of the ball of radius $\sqrt{rg}/2$ in its span contains at least the exponential of this minus log covolume many points. Indeed the ball contains a unit cube and we average over a fundamental domain. Subtract one point to return to a centered ball of radius $\sqrt{rg}$. This proves (8), including when $l=0$.

## Packing the image and the largest fiber

The signed solutions in (1) lie in the ball in (8) with $C=2$. This also bounds the size of every fiber by subtraction of a single member. To bound the image, lift one representative per distinct image and add to each representative all solutions counted by (8) with $C=1$. The translates are disjoint since equality would imply equality of native images, hence of reduced ones. They lie in the ball of radius $2\sqrt{rg}$ in $\Lambda^r$. Apply (8) to the zero matrix for this last count. It gives $rK+O(E_r)$ in logs, so

~~~math
                       \ln|A X^r|\le rK-J(A)+O(E_r).
~~~

A largest fiber on $Y^r$ therefore has log size at least $J(A)-O(E_r)$. Its differences from one fixed member give that many signed solutions on $\mathcal C^r$. Finally the upper bound for a fiber and the input count give the reverse image bound. This completes the proof of (1).

## A test with four digits

One can use just a single row with coefficients $1,a$. For **every** positive integer $`a\le b_*`$, (1) and (2) imply

~~~math
 \boxed{\displaystyle
   0\le \min\{2S,\ln |(a+1)B|\}-\ln |B+a\cdot B|
                         \ll d+QT\rho^{2/5}
                         \ll Q\rho^{1/3}/T .}                       \tag{10}
~~~

Indeed the single minimum is $\sqrt{1+a^2}$. The difference of its logarithm from $\ln(a+1)$ is bounded. The left inequality follows by counting input pairs and by inclusion. Here $a\cdot B$ denotes scalar multiplication, whereas $(a+1)B$ is repeated addition.

In fact (10) holds for **all** positive integers with $d\ln(3+a)\le n/4$. At a fixed $a$ the first set of outputs uses only the digits $0,1,a,a+1$ at each position. The other set uses every digit from zero through $a+1$. The threshold in (10) is where the full digit interval reaches the number of binary pairs.

Consequently it would suffice to prove the following finite separation. At every sufficiently large $j$ and every pair with $\rho$ sufficiently small in the [near-minimum range](an-ordinary-rank-test-on-the-residue-classes-of-a-word.md#what-would-prove-uniform-growth), some $a$ between $2$ and the first $b$ with $|bB|\ge |B|^3$ satisfies

~~~math
               |B+a\cdot B|\le
         \min\{|B|^2,|(a+1)B|\}\exp(-Q\rho^{1/3}/\sqrt T).
~~~

This would contradict (10) as $T\to\infty$. The required separation remains open.

## The Abel mean and a sharp cutoff using only four digits

There is also a calibration using the four-digit sets alone. At the same multiplier define

~~~math
     R_k=2S-\ln |B+2^k\cdot B|,\qquad
     m=\min\{1\le k\le n:R_k\le S/2\} .
~~~

Use $m=n$ if the list is empty. On the selected sequence $m\to\infty$ and, writing $\delta=d+QT\rho^{2/5}$,

~~~math
 \boxed{\displaystyle
         R_k=S(1-k/(2m))_++O(\delta)
           \qquad (1\le k\le m/(4\rho)).}                            \tag{11}
~~~

Indeed (1) gives $R_k=(S-dk\ln2)_++O(\delta)$ up to $d\ln(3+2^k)\le n/4$. Already at $\lceil S/(d\ln 2)\rceil$ this is $o(S)$. The first crossing has $dm\ln 2=S/2+O(\delta)$ by applying the estimate on both sides. This proves $m\to\infty$ and puts all the displayed indices inside the lifting range. Replacing the slope costs $O(\delta)$ through $3m$, and later both positive parts vanish.

Consequently for each fixed $t>0$ and $z=\exp(-t/m)$,

~~~math
 \begin{aligned}
  \frac1{mS}\sum_{1\le k\le tm} R_k
                 &=\int_0^t (1-x/2)_+\,dx +O_t(\delta/S),
  \\ \frac{1-z}{S}\sum_{k\ge1} z^{k-1} R_k
                 &=1-\frac{1-e^{-2t}}{2t}
                         +O_t(\delta/S+e^{-t/(4\rho)}).
 \end{aligned}                                                       \tag{12}
~~~

In the second line use $0\le R_k\le S$ for the tail. The main term integrates $(1-x/2)_+$ against $`t e^{-tx}\,dx`$. Each Riemann sum error is $O_t(1/m)=O_t(\delta/S)$. This infinite sum is itself a finite experiment since $2^k\bmod p$ is periodic. At $t=1$ the two predicted values are $3/4$ and $(1+e^{-2})/2$ respectively.
