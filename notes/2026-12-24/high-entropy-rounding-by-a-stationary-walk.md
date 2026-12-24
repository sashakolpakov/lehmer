# High entropy rounding by a stationary walk

## Multiplicity of every central reading

Let $`\beta`$ be a nontorsion algebraic unit with log Mahler measure $`h>0`$ sufficiently small. Use natural logarithms and set $`L=\ln(1/h)`$. For $`z\in\mathbb Z[\beta]`$ let

~~~math
       r_t(z)=\#\left\{b\in\{0,1\}^t:\sum_{j=0}^{t-1}b_j\beta^j=z\right\}.
~~~

In conditions on real coefficients, equality is in the real power-basis space, equivalently simultaneous at all conjugates. There is an absolute constant $`C`$ such that for all sufficiently large $`t`$ depending on $`\beta`$,

~~~math
 \boxed{\begin{gathered}
 z\in\mathbb Z[\beta],\qquad
 2z=\sum_{j=0}^{t-1}(1+v_j)\beta^j,\qquad |v_j|\le h
 \\ \Longrightarrow\qquad
 \ln r_t(z)\ge t\big(\ln 2-h-C h^2L^3\big).
 \end{gathered}}                                                       \tag{1}
~~~

In fact the same bound holds for $`\max |v_j|\le 1/100`$ and $`\sum v_j^2\le h^2 L^3 t`$. The starting length is uniform in the reading. The more general lower bound (11) below keeps the quadratic cost of the offsets for every $`\max |v_j|\le1/100`$. The leading loss $`h`$ is sharp for a statement covering all these readings, as shown at the end. There is no bound on the degree in terms of $`h`$ assumed here.

We first count sign sequences in a triangular rounding problem. A stationary walk supplies choices with small average bias and strictly bounded bias at every step. A second distribution supplies a correction if the walk has too little freedom at a particular history. The proof uses the label sorting construction of [Hollom, Lemma 3.2](https://hexagonmath.org/pdf/2612.00337v1#page=4). We give the details because the small size of a correction at the other steps matters for the exponent.

## Two densities with small translation costs

Fix $`\delta=1/1000`$. Let $`R`$ be a real matrix with $`n`$ columns. Its first $`n`$ rows form a strictly lower triangular matrix $`M`$. Suppose

~~~math
 \begin{gathered}
  \|M\|_{2\to2}\le3,\qquad \|M\|_{\mathrm F}^2\le n(e^{2h}-1),
  \qquad \max_i\|\mathrm{row}_i(M)\|^2\le e^{2h}-1,
  \\ c h\le\ell\le C h L,\qquad D>0,\qquad \max_j D_{jj}\le\ell,
        \\ \|R_i\|^2\le C h,\qquad R_i^\top D^{-1}R_i\le C\ell
                \quad(1\le i\le n),
 \end{gathered}                                                         \tag{2}
~~~

where $`R_i`$ is column $`i`$ and $`D`$ is real symmetric positive definite. We assume also that $`M`$ is the leading section of a real strictly lower triangular operator $`\mathcal M`$ on $`\ell_2(\mathbb N)`$ for which

~~~math
     \mathcal A=I-\mathcal M,\qquad
     \mathcal A^*\mathcal A=e^{2h}I .
~~~

This last assumption will only be used in the entropy estimate. All constants are absolute. Put $`\epsilon=h L^{3/2}`$ and $`T=\sqrt{20L}`$. For a density $`f`$ write $`Q_f(v)=\int|\partial_v\sqrt f|^2`$. We will use two even compactly supported densities,

~~~math
 \begin{array}{lll}
 f & \|z\|_\infty\le\delta/2 & Q_f(R_i)\ll\epsilon^2,
 \\ p & \|R y\|_\infty\le\delta & Q_p(e_i)\ll\epsilon^2 .
 \end{array}                                                            \tag{3}
~~~

Here $`f`$ is in the output space and $`p`$ in the input space. Bounds in the middle column hold throughout the respective supports.

The following cutoff estimate is useful. Start with a centered Gaussian of positive definite covariance $`\Sigma`$, and multiply its density by factors $`\eta(a_j^\top z)`$ before normalizing. Suppose $`a_j^\top\Sigma a_j\le T^{-2}`$ for each $`j`$. Take $`\eta`$ even and log-concave, equal to one on $`[-1,1]`$, zero off $`[-2,2]`$, with $`|\eta''|+(\eta')^2/\eta`$ bounded in the interior. For example use $`[1-((|x|-1)_+)^3]_+^3`$. For the resulting density $`g`$,

~~~math
  4Q_g(v)\le v^\top\Sigma^{-1}v+
           C e^{-T^2/2}\sum_j |a_j^\top v|^2 .                          \tag{4}
~~~

Indeed integration by parts expresses the left side as the expectation of $`-\partial_v^2\ln g`$ on the positive set. The factors and their first derivatives vanish at their outer boundaries. With factor $`j`$ omitted, the marginal in $`a_j^\top z`$ for nonzero $`a_j`$ is the original Gaussian marginal times an even log-concave tilt up to normalization. This follows by conditioning on that coordinate and applying the Prékopa marginal theorem in the independent Gaussian coordinates. Such a tilt is decreasing in absolute value and the probability outside $`[-1,1]`$ is at most $`2e^{-T^2/2}=2h^{10}`$. Restoring the factor costs at most two in normalization. Since $`\eta(\ln\eta)''`$ is bounded and zero on $`(-1,1)`$, its contribution in the derivative formula, with the factor included, gives (4).

Set $`A=4T/\delta`$. For $`f`$ take $`\Sigma=D/(\ell A^2)`$ and factors with arguments $`4z_j/\delta`$. For $`p`$ take

~~~math
       \Sigma^{-1}= h^2 I+\ell A^2 R^\top D^{-1} R
~~~

and arguments $`2(Ry)_j/\delta`$ and $`h y_i/T`$. Indeed $`R\Sigma R^\top\preceq D/(\ell A^2)`$ by the displayed precision matrix, and $`\Sigma\preceq h^{-2}I`$. Thus all Gaussian variances of the arguments have the required bound. Applying (4) and (2) proves (3) in both cases.

## A stationary walk with a pointwise drift bound

Start $`Z_0`$ with density $`f`$. In step $`i`$ let $`Z_i=Z_{i-1}+R_i X_i`$ where $`X_i`$ takes values $`0,\pm a`$ with $`a=16`$. Write $`b=a R_i`$ and $`K=64`$. Define

~~~math
 \begin{aligned}
 g_k(z)&=\min_{r\in\mathbb Z,\ -k+1\le r\le k} f(z+r b),
 \\ g(z)&=\frac1{2K}\sum_{k=1}^K g_k(z),
 \\ p_+(z)&=g(z)/f(z),\qquad p_-(z)=g(z-b)/f(z).
 \end{aligned}
~~~

Use these probabilities for $`X_i=\pm a`$ given $`Z_{i-1}=z`$, with the remaining probability at zero. On $`f=0`$ one may stay put. Both probabilities are at most $`1/2`$. The probability flux in either direction on a translated pair is given by $`g`$, so the distribution $`f`$ is preserved. In particular the walk satisfies $`\|RX\|_\infty\le\delta`$.

Put $`q(z)=a(p_+(z)-p_-(z))`$. The two inequalities $`g_{k+1}(z)\le g_k(z-b)`$ and $`g_{k+1}(z-b)\le g_k(z)`$ give

~~~math
      |q(z)|\le a/(2K)=1/8,\qquad
      \mathbb E_f\big[q^2+(1-p_+-p_-)^2\big]\ll\epsilon^2.               \tag{5}
~~~

For the second bound, $`|p_+-p_-|\le1-p_+-p_-`$. Both numerator sums defining the probabilities are bounded below after division by $`2K`$ by half the minimum of $`f(z+rb)`$ over $`|r|\le K`$. Hence the integral of the squared deficit against $`f`$ is at most

~~~math
     4\sum_{r=-K}^K\int
           (\sqrt{f(z)}-\sqrt{f(z+rb)})^2\,dz\ll Q_f(R_i).
~~~

This uses the $`L^2`$ translation bound from the directional derivative. All estimates are independent of the step, output dimension and number of steps.

## Choosing small corrections until one is needed

The second density $`p`$ gives a sequential rule for numbers $`y_1,\ldots,y_n`$. After any previous choices under the rule, the allowed values of $`y_i`$ include an interval in $`[-3,3]`$ of length at least $`3-O(\epsilon)`$. Every completed list satisfies $`\|R y\|_\infty\le\delta`$. In particular at each step one can choose $`|y_i|\ll\epsilon`$. One can also meet one of the two targets $`w-1,w+1`$ for any $`|w|\le1/4`$, since the gaps they leave in $`[-3,3]`$ have length at most $`9/4`$.

To verify this, prepare binary labels in order $`n,\ldots,1`$. Given a current density $`F(x,b)`$ with earlier prepared labels $`b`$, use the densities

~~~math
   \frac12\max\{F(x+3e_i,b),F(x-3e_i,b)\},
   \qquad
   \frac12\min\{F(x+3e_i,b),F(x-3e_i,b)\}
~~~

for new label zero and one respectively. This preserves the mean vector, total mass and earlier label probabilities. The total variation distance from any translate cannot increase since sorting a pair is nonexpansive in $`\ell_1`$. Initially the distance from translation by $`6e_i`$ is at most $`6\sqrt{Q_p(e_i)}`$ by Cauchy–Schwarz applied to the square roots. Thus each new label one has probability at least $`(1-O(\epsilon))/2`$.

Remove the labels in order $`1,\ldots,n`$. Each point with label zero can go back to at least one available parent in the preceding positive set by a shift $`\pm3e_i`$, and we choose one measurably. Each point with label one can go back to either parent. Send any common proportion of this latter mass to the positive shift and the rest to the negative shift. The remaining labels are kept, hence their probabilities are unchanged. The attainable change in mean at this step has the asserted interval length. Let $`y_i`$ be this change. At the end the mean is $`y`$ because the initial mean was zero, and lies in the convex hull of the support of $`p`$. This proves the rule.

## Coupling a sign to each step

We count signs $`S_i`$ for which some $`u\in\mathbb R^n`$ satisfies

~~~math
      S-v=(I-M)u,\qquad
      \|u\|_\infty\le 19,\qquad \|R u\|_\infty\le2\delta .               \tag{6}
~~~

Here $`v`$ is any deterministic input with $`|v_i|\le1/100`$. Write $`B=\|v\|_2`$. We will prove

~~~math
 \ln\#\{S:\text{(6) holds}\}
    \ge n(\ln2-h)-\frac{B^2}{2}-
       C\left[n h^2 L^3+\sqrt{n}\,hL^{3/2} B+\sum_i v_i^4\right].           \tag{7}
~~~

Let $`\mathcal F_i`$ be the history of the first $`i`$ signs. Couple these signs to the walk so that each sign, given preceding signs, is independent of the entire preceding walk. Marginally the walk keeps the transition probabilities above. Set

~~~math
          m_i=\mathbb E[X_i\mid\mathcal F_i],\qquad u_i=m_i+y_i .
~~~

The correction $`y_i`$ will be predictable, that is, $`\mathcal F_{i-1}`$-measurable. The asserted conditional independence ensures that $`m_i=\mathbb E[X_i\mid\mathcal F_n]`$. At the beginning of step $`i`$ the quantity $`a_i=(Mu)_i`$ is known and has $`|a_i|\le 2\delta`$. Indeed the preceding $`m_j`$ are still the conditional means given $`\mathcal F_{i-1}`$. Row $`i`$ uses only earlier coordinates, so the walk bound applies to their means, and an arbitrary continuation of the correction rule similarly bounds the contribution of $`y`$.

With $`p_\pm,q`$ evaluated at $`Z_{i-1}`$ in the current step, use the notation $`\mathbb E_-`$ for expectation given $`\mathcal F_{i-1}`$. Put $`\bar q_i=\mathbb E_- q`$. Call the history good if $`\mathbb E_-(p_++p_-)\ge3/4`$.

* On a good history choose a correction with $`|y_i|\ll\epsilon`$. Draw a fresh sign with mean $`d_i=\bar q_i+y_i+v_i-a_i`$. This is possible by (5), with $`|d_i|\le1/4`$ for small $`h`$. Given this sign and the preceding walk, change the probabilities for $`\pm a`$ to

~~~math
       p_\pm\ \mathbin{\pm}
       \ \frac{S_i-d_i}{2a}
       \frac{\min(p_+,p_-)}{\mathbb E_-\min(p_+,p_-)} .
~~~

The denominator in the final fraction is greater than $`0.35`$ by the good history condition and the pointwise drift bound. Both modified probabilities are nonnegative and their sum is unchanged. Averaging over the fresh sign restores the walk transition even given its entire past and the preceding signs. This coupling gives $`m_i=\bar q_i+S_i-d_i`$, as wanted.

* Otherwise use the correction rule to choose a deterministic sign given the history, with $`y_i=S_i-v_i+a_i-\bar q_i`$. The shift of the two targets has absolute value below $`1/4`$ by (5). Keep the original walk transition, so $`m_i=\bar q_i`$ and $`d_i=S_i`$.

Fix all the permitted choices deterministically on each sign history. In particular $`y_i`$ is selected before the fresh sign on a good history, and on the other histories the sign itself is already determined by $`\mathcal F_{i-1}`$. The equations in (6) now hold. The size bounds follow from the bounds on $`X_i,y_i`$, the conditional-mean identity, and the two bounds on $`RX`$ and $`Ry`$. In particular no terminal event needs to be imposed on the signs.

## Entropy of the signs

With $`e_i=S_i-d_i`$ now denoting martingale differences, in both cases above we have

~~~math
 u=e+w,\qquad w_i=\bar q_i+y_i,\qquad
 \mathbb E\|w\|_2^2\ll n\epsilon^2 .
~~~

Indeed (5) and conditional Jensen bound the mean square of $`\bar q_i`$ and the probability of a history failing the good condition by $`O(\epsilon^2)`$ at each step. This also bounds $`\mathbb E y_i^2`$ by the size of the two kinds of corrections. Consequently, writing $`d=(d_i)`$,

~~~math
 \begin{aligned}
 d&=-Me+r,\qquad r=v+(I-M)w,
 \\ \big(\mathbb E\|r\|_2^2\big)^{1/2}&\le B+O(\sqrt n\,\epsilon),
 \\ \mathbb E\|Me\|_2^2&\le\|M\|_{\mathrm F}^2\le n(e^{2h}-1).
 \end{aligned}                                                         \tag{8}
~~~

For the last line use orthogonality and conditional variance at most one. There is an exact cancellation that improves on the triangle inequality in (8). Extend $`e,w,v`$ by zeros and take the full output

~~~math
     \widetilde d=-\mathcal M e+\mathcal A w+v .
~~~

Its first $`n`$ terms give $`d`$. Both $`w`$ and $`\mathcal A w`$ are predictable over the first $`n`$ steps by lower triangularity. Thus

~~~math
 \begin{aligned}
  \mathbb E\langle\mathcal M e,\mathcal A w\rangle
  &=\mathbb E\langle e,\mathcal A w\rangle
          -e^{2h}\mathbb E\langle e,w\rangle=0,
  \\ \mathbb E\langle\mathcal M e,v\rangle&=0 .
 \end{aligned}
~~~

Every full column of $`\mathcal M`$ has squared norm $`e^{2h}-1`$ because the corresponding column of $`\mathcal A`$ has diagonal entry one. Orthogonality of the differences therefore gives

~~~math
 \mathbb E\|d\|_2^2\le\mathbb E\|\widetilde d\|_2^2
      \le n(e^{2h}-1)+B^2+O(n\epsilon^2+\sqrt n\,\epsilon B).
~~~

Each coordinate of $`Me`$ has fourth moment $`O(h^2)`$ by the row norm bound and the conditional Hoeffding inequality, since each centered difference has conditional range of length at most two. Thus

~~~math
 \begin{aligned}
 \sum_i\mathbb E d_i^4
    &\le 128\sum_i\big(\mathbb E (Me)_i^4+v_i^4\big)
                  +4\mathbb E\|(I-M)w\|_2^2
    \\ &\ll n(h^2+\epsilon^2)+\sum_i v_i^4
 \end{aligned}
~~~

by separating $`|d_i|\le 2|v_i-(Me)_i|`$ from the complementary case and using $`|d_i|\le1`$. A sign of mean $`x`$ has entropy at least $`\ln2-x^2/2-Cx^4`$ on the whole interval $`[-1,1]`$. Apply the chain rule using the preceding second and fourth moment estimates. The quadratic loss is at most $`n(e^{2h}-1)/2+B^2/2+O(n\epsilon^2+\sqrt n\,\epsilon B)`$. The entropy is at most the logarithm of the support size, proving (7).

## A triangular matrix from one end of a word

Take the list $`\Lambda`$ of all conjugates of $`\beta`$ of modulus below one. For use from the other end take instead the inverses of all conjugates of modulus above one. Each list is closed under complex conjugation and in either case the product of the absolute values is $`e^{-h}`$, since $`\beta`$ is a unit. In particular the determinant in real embedding coordinates uses both members of each complex pair.

Use the [power series for a contracting map](../2026-12-19/a-dimension-independent-determinant-condition-for-binary-self-affine-sets.md#from-a-finite-matrix-to-an-infinite-expansion)

~~~math
    A(z)=\prod_{\lambda\in\Lambda}
       \frac{1-z/\lambda}{1-\overline\lambda z},
    \qquad m(z)=1-A(z)=\sum_{k\ge1}m_k z^k .
~~~

It has real coefficients and is analytic on a neighborhood of the closed disk. On the circle $`|A|=e^h`$. Circle integrals below use normalized arc length. We need two estimates,

~~~math
       \int |m|^2=e^{2h}-1,\qquad
       c h\le \ell:=\int |m|\le C h L .                                \tag{9}
~~~

The first is Parseval since $`A(0)=1`$. For the second, $`F=e^{-h}A`$ is inner with $`F(0)=a=e^{-h}`$. Its boundary distribution is the Poisson measure at $`a`$, as all nonnegative integer moments are $`a^k`$ by the mean value formula, and negative moments follow by conjugation. Therefore

~~~math
      \ell=\frac{1-a^2}{a}\int\frac{1}{|z-a|}
           \ll h\ln(1/h),
~~~

where $`|z|=1`$ and $`|z-a|\asymp h+|\arg z|`$ for the principal argument. The lower bound follows from the first estimate and $`\sup|m|\le 1+e^h`$.

The full operators $`\mathcal M,\mathcal A`$ are multiplication of coefficient series by $`m,A`$ respectively. Parseval and the constant boundary modulus of $`A`$ give the required scaled isometry. Use indices starting at zero for finite coefficient lists. For an input of length $`n`$ include the first $`s\ge n`$ output coefficients of multiplication by $`m`$ as rows of $`R`$, and take $`M`$ to be the first $`n`$ of these rows. The norm and squared row and column bounds for this part follow from (9) and $`\sup|m|`$. Use as the corresponding block of $`D`$ the real Toeplitz matrix whose quadratic form is

~~~math
                x^\top D_0 x=\int |m(z)|
                         \left|\sum_{j\lt s}x_j z^j\right|^2.
~~~

It is positive definite with diagonal $`\ell`$. For the truncated multiplication column $`c_i`$ we have $`|x^\top c_i|^2\le \ell x^\top D_0 x`$ by Cauchy–Schwarz with weight $`|m|`$. This gives $`c_i^\top D_0^{-1}c_i\le\ell`$ at every truncation.

For each neutral conjugate $`\zeta`$, include the real and imaginary parts of

~~~math
           \kappa\sum_{j\lt n}\zeta^j ((I-M)u)_j
~~~

as extra rows acting on $`u`$, also including inverse neutral conjugates when using reversed order. Each entry before scaling is bounded by $`1+\sum_k|m_k|<\infty`$. Choose $`\kappa>0`$ depending only on the fixed unit so that the combined squared norm on each column from the extra rows is at most $`h^4`$. Use $`\ell I`$ for this extra block of $`D`$. Conditions (2) now hold with absolute constants.

Writing $`U(z)=\sum_{i<n}u_i z^i`$, the rounding result gives signs whose discrepancy polynomial $`P(z)=\sum_{i<n}(S_i-v_i)z^i`$ satisfies

~~~math
       A(z)U(z)=P(z)+z^n\sum_{k\ge0}c_k z^k,\qquad
       |c_k|\le 2\delta,\qquad |c_k|\le C_\beta\rho^k,                 \tag{10}
~~~

for some $`\rho=\rho_\beta<1`$. Indeed $`c_k`$ is the negative output of multiplication by $`m`$ at index $`n+k`$, and the second bound follows by summing the exponentially decaying coefficients against $`|u_i|\le19`$. Choose $`s-n`$ so large depending only on $`\beta`$ that this second bound already gives $`2\delta`$ beyond the truncation. Within the truncation use (6). We have also ensured $`|P(\zeta)|\le C_\beta`$ at the relevant neutral points. In particular these bounds hold on the entire support counted in (7).

## Exact completion in the middle

Use a middle block of $`b`$ sites, with $`b`$ sufficiently large depending only on $`\beta`$. On the left portion of length $`n_1`$ use (10) in forward order with the first list. On the right portion of length $`n_2=t-b-n_1`$ use (10) in reverse order with the second list, reversing the input offsets there. Take the two lengths as equal as possible. Denote the discrepancy polynomials by $`P_1,P_2`$ and their tail coefficients by $`c_{1,k},c_{2,k}`$. We show that **every pair** of resulting exterior sign lists admits an exact binary completion.

Begin with the real sign offsets $`v_{n_1+k}`$ in the middle and add $`c_{1,k}+c_{2,b-1-k}`$ for $`0\le k<b`$. In the embedding at a conjugate $`\lambda`$, use coordinates divided by $`\lambda^{n_1}`$ for $`|\lambda|\le1`$ and by $`\lambda^{n_1+b-1}`$ for $`|\lambda|>1`$. Further divide the neutral coordinates by $`\sqrt b`$. The resulting total discrepancy, including the two rounded portions and these added middle coefficients, is $`o_\beta(1)`$ as $`b`$ grows, uniformly in the exterior lengths and choices.

Indeed for $`|\lambda|<1`$ the left discrepancy in these coordinates is

~~~math
        \lambda^{-n_1}P_1(\lambda)
                       =-\sum_{k\ge0} c_{1,k}\lambda^k
~~~

by (10) and $`A(\lambda)=0`$. Adding the first $`b`$ terms of the correction leaves a vanishing tail. The right signs contribute $`O_\beta(|\lambda|^b)`$ by a geometric series, and the right correction contributes at most $`C_\beta\sum_{k<b}\rho^{b-1-k}|\lambda|^k=o_\beta(1)`$. For $`|\lambda|>1`$ reverse the same calculation at $`\lambda^{-1}`$. At neutral points the exterior discrepancies are bounded before the factor $`1/\sqrt b`$ by the extra rows, and the two tails have bounded absolute sums by (10).

In these same coordinates the matrix of middle columns has uniformly bounded right inverse for large $`b`$ at fixed $`\beta`$. To see this, include both members of every conjugate pair and use the complex row Gram matrix. The rows are $`(\lambda^k)_{k<b}`$ at contracting points, $`(\lambda^{k-b+1})_{k<b}`$ at expanding points and $`(\lambda^k/\sqrt b)_{k<b}`$ at neutral points. The first and second diagonal blocks converge to positive definite Gram matrices by geometric convergence and Vandermonde independence. The neutral block tends to the identity by summing geometric series at distinct points. All cross blocks tend to zero by the same bounds used for the discrepancies. Thus a further real correction of sup norm $`o_\beta(1)`$ cancels the discrepancy exactly, taking real parts of a solution because the data respect conjugation.

Choose $`b`$ so large that the last correction has sup norm at most $`1/100`$. The resulting real middle sign coefficients have absolute values at most $`1/100+4\delta+1/100`$. After conversion back to binary coefficients they differ from $`1/2`$ by at most $`0.012`$. The remaining target after subtracting the chosen exterior **bits** from $`z`$ and dividing by $`\beta^{n_1}`$ belongs to $`\mathbb Z[\beta]`$, since $`\beta`$ is a unit. Apply the [central inclusion (6) on an interval](covering-the-relations-on-a-periodic-set-of-sites.md#the-oblique-cube-and-binary-readings) with the full set of sites. Its generation condition holds by the power basis, and the [two neighbor Gram bounds](the-sharp-cost-of-partitioning-the-powers-of-a-unit.md#gram-matrices-at-either-end) give the required small leverage for all sufficiently long intervals at the fixed unit. Increasing $`b`$ once more if necessary, we obtain actual bits with exactly this remaining reading.

Different pairs of exterior sign lists give different full words. Add the two bounds (7), using Cauchy–Schwarz for the terms linear in the two offset norms. The fixed $`b`$ missing positions cost $`O_\beta(1)`$, which is at most $`t h^2 L^3`$ for all sufficiently large $`t`$ depending only on $`\beta`$.

Consequently there are absolute $`h_0,C>0`$ such that, for every algebraic unit $`\beta`$ with $`0<h<h_0`$, every $`t\ge t_0(\beta)`$, every $`z\in\mathbb Z[\beta]`$ and every $`v\in\mathbb R^t`$ satisfying

~~~math
 \|v\|_\infty\le 1/100,\qquad
      2z=\sum_{j=0}^{t-1}(1+v_j)\beta^j
~~~

simultaneously at all conjugates, one has

~~~math
 \boxed{\displaystyle
 \ln r_t(z)\ge t(\ln2-h)-\frac12\|v\|_2^2
    -C\left[\sqrt t\,h L^{3/2}\|v\|_2+
             \sum_{j=0}^{t-1}v_j^4+t h^2 L^3\right].}                 \tag{11}
~~~

For $`\sum v_j^2\le h^2 L^3 t`$ the entire offset cost is $`O(h^2 L^3 t)`$, proving (1) and its stated extension.

## The number of central readings

At the fixed unit, the smaller region in (1) contains at least $`\exp(ht-O_\beta(1))`$ integral points for all sufficiently large $`t`$. Here are details to ensure this assertion also holds in the presence of neutral conjugates.

Write $`V`$ for the matrix of powers $`1,\ldots,\beta^{t-1}`$ in the integral power basis. The image $`V[-h/4,h/4]^t`$ covers the real power-basis space modulo the integer lattice for all large $`t`$. Indeed use independent coefficients each the sum of two uniforms on $`[-h/8,h/8]`$. At every nonzero dual lattice vector the Fourier coefficient of the image modulo the lattice tends to zero. Every consecutive block of $`d=\deg\beta`$ columns is a basis, hence gives at least one nonzero integer pairing. Each such pairing contributes a squared sinc factor bounded strictly below one in absolute value uniformly over nonzero integers at fixed $`h`$. The first $`d`$ columns alone give a summable majorant by the product of these squared sinc factors. Thus the periodized densities converge uniformly to one, proving the coverage.

The volume of this same image is at least $`c_\beta e^{ht}`$. In embedding coordinates divide expanding rows by $`\lambda^{t-1}`$, leaving the others unchanged. The real volume scaling is $`e^{-h(t-1)}`$. The normalized image contains a ball of fixed positive radius, since even the matrix with the neutral rows additionally divided by $`\sqrt t`$ has a bounded right inverse by the preceding Gram argument. A fixed change of coordinates returns to the power basis.

Round every point of this image translated by $`V\mathbf1/2`$ to an integer point by a displacement in the same symmetric image, using the covering. One can do this periodically, rounding on a half-open fundamental cube by the first feasible integer shift and translating. Each integer point then receives volume at most one. All outputs lie in the region of (1), proving the count. Since the multiplicities over all readings sum to $`2^t`$, some central reading has log multiplicity at most $`t(\ln2-h)+O_\beta(1)`$. This gives the claimed sharp leading loss.

More generally take a union of the regions

~~~math
       V\frac{\mathbf1+a}{2}+ V[-h/2,h/2]^t,\qquad
       \|a\|_\infty\le 1/200,\qquad
       \|a\|_2\le \tfrac12 h L^{3/2}\sqrt t .
~~~

For each center the same covering and volume argument gives at least $`\exp(ht-O_\beta(1))`$ integral points. Every integral point anywhere in the union has an offset $`v`$ with $`\|v-a\|_\infty\le h`$ for some such $`a`$, hence satisfies the mean-square version of (1). The multiplicity estimate holds simultaneously, regardless of the number of approximations or their overlap.
