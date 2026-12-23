# Small-height determinants and a unit equation in powers of one base

## A count uniform in the base and coefficients

Let $\beta$ be a nontorsion algebraic unit. Use its absolute logarithmic height $h(\beta)=\ln M(\beta)/[\mathbb Q(\beta):\mathbb Q]$. Fix $u\ge1$, nonzero complex coefficients $`a_1,\ldots,a_u`$, and $B\ge0$. Count integer tuples $`(n_1,\ldots,n_u)`$ satisfying

~~~math
           \sum_{j=1}^u a_j\beta^{n_j}=1,\qquad
           |n_j|h(\beta)\le B,                                        \tag{1}
~~~

with no vanishing nonempty subsum on the left. Take $m=(u+1)!$ and $\eta=(2m)^{-48}$.

**Theorem.** The number of these tuples is at most

~~~math
   \boxed{\displaystyle
    \left[\left(1+\frac{2B(u+1)}{\eta}\right)(u+1)m^2\right]^u.}        \tag{2}
~~~

The [unrestricted count](#removing-the-height-cutoff) is at most $\exp(O(u^2\ln(2u)))$ for the same base and arbitrary nonzero complex coefficients. With the cutoff, [merging two phases at a time](#merging-two-phases-at-a-time) gives the stronger bound $\exp(O(u\ln(2u+B)))$. For integers $k\ge u$ and $B=k\ln(k+1)$ this is $\exp(O(u\ln(2k)))$. All constants are absolute. For comparison, [Amoroso and Viada, Theorem 6.2](https://iris.unito.it/retrieve/handle/2318/1944876/1212223/Duke5.pdf#page=27) gives an unrestricted bound $(8u)^{4u^4(2u+1)}$ for a general rank-$`u`$ group in $u$ variables over an algebraically closed field of characteristic zero.

The main step is to partition the possible exponents so that every vanishing minor of the solution matrix in one box is identically zero as a Laurent polynomial. The linear form in (1) can then be replaced on that box by one with few monomials in each coefficient. Cancellation of equal exponents determines the solutions by a tree.

## One angular moment at small height

For a nontorsion algebraic unit $\gamma$ of degree $d$ write $h=h(\gamma)$ and $`z_i=r_i e^{\mathrm i\theta_i}`$ for its conjugates. Thus

~~~math
   \sum_i\ln^+ r_i=dh,\qquad
   \sum_i|\ln r_i|=2dh,\qquad h(\gamma^j)=|j|h .
~~~

The last identity follows by counting the embeddings with their equal multiplicities over the smaller field. The height is positive. Otherwise all conjugates would have modulus one, so all positive powers would have bounded degree and bounded integral coefficients in their minimal polynomials, forcing repetition.

We first record $h\ge1/(32d^3)$. By [Bertrand's postulate](https://mathworld.wolfram.com/BertrandsPostulate.html) take a prime $`4d^2<l<8d^2`$. The $`z_i^l`$ are distinct, since a nontrivial $l$-th root of unity would have degree $l-1>d^2$ whereas $`z_i/z_j`$ has degree at most $d^2$. These powers are disjoint from the $`z_i`$ by the height identity. For the minimal polynomial $P$ of $\gamma$ the algebraic integer $P(\gamma^l)$ is divisible by $l$, by the Frobenius congruence. Its nonzero norm therefore has magnitude at least $l^d$. This is the product of cross differences in the Vandermonde determinant on the two lists, up to sign. Each within-list product has magnitude at least one by the nonzero integral discriminant. Hadamard on the $2d$ rows now gives

~~~math
     l^d\le (2d)^d\exp((2d-1)(1+l)dh),
~~~

which proves the claimed lower bound.

For $`0<\rho<1`$, the discriminant of the original list also yields

~~~math
  \rho\left|\frac1d\sum_i e^{\mathrm i\theta_i}\right|^2
       \le 2h-\tfrac12\ln\rho+\frac{4h}{1-\rho}
                   +\frac1d\ln\frac1{1-\rho}.                       \tag{3}
~~~

Indeed for $`\theta=\theta_i-\theta_j`$ divide $`|z_i-z_j|`$ by the larger radius. The result is at most

~~~math
     |1-e^{\mathrm i\theta}|+|\ln r_i|+|\ln r_j|
       \le \rho^{-1/2}|1-\rho e^{\mathrm i\theta}|
                                  +|\ln r_i|+|\ln r_j| .
~~~

The first term on the right is at least $1-\rho$. Take logs using $\ln(A+b)\le\ln A+b/A$ and sum over ordered distinct pairs. The left side before division by the larger radius has nonnegative log sum. The log of that radius is at most $`\ln^+ r_i+\ln^+ r_j`$. To estimate the angular sum, include the diagonal and expand

~~~math
   \sum_{i,j}\ln|1-\rho e^{\mathrm i(\theta_i-\theta_j)}|
       =-\sum_{v\ge1}\frac{\rho^v}{v}
                            \left|\sum_i e^{\mathrm i v\theta_i}\right|^2 .
~~~

Keeping the first term and subtracting $d\ln(1-\rho)$ proves (3).

In particular for $m\ge2$, $t=2m$ and $h\le t^{-48}$, choose $\rho=1-t^{-8}$. Then $1/d\le4t^{-16}$ by the lower bound on height. The right side of (3) is at most $2t^{-48}+t^{-8}+4t^{-40}+32t^{-16}\ln t\le2t^{-8}$. Consequently

~~~math
                 \left|\frac1d\sum_i e^{\mathrm i\theta_i}\right|
                     \le 2t^{-4}\le\frac1{4m}.                        \tag{4}
~~~

## Short intervals of exponents

Suppose $`e_1,\ldots,e_v`$ are distinct integers with $v\le m$ and

~~~math
          \max_{i,j}|e_i-e_j|h(\beta)\le(2m)^{-48}=\eta .
~~~

Then the powers $`\beta^{e_j}`$ are linearly independent over $\mathbb Q$. Suppose a rational relation exists. Divide by its term with coefficient of largest magnitude and renumber to obtain

~~~math
                   1+\sum_{j=2}^v c_j\beta^{e_j-e_1}=0,\qquad
                             |c_j|\le1.
~~~

At a uniform embedding $\sigma$ of $\mathbb Q(\beta)$ let $`w_j=\sigma(\beta^{e_j-e_1})`$, $`U_j=w_j/|w_j|`$ and $`a=\max_{j\ge2}|\ln|w_j||`$. The single-term case is immediate. For the others, $\mathbb E a\le2m\eta$. The embedded relation gives

~~~math
          \left|1+\sum_{j=2}^v c_j U_j\right|
                 \le m\min(1,e^a-1)\le 2ma.
~~~

Its expectation is at most $4m^2\eta$. But (4) applied to each nonzero power gives $`|\mathbb E U_j|\le1/(4m)`$, since the embedding multiplicities are uniform. The same expectation is therefore at least $1-(v-1)/(4m)$. This contradiction proves independence. It allows arbitrary rational coefficients in every minor below.

## Determinants in one box

Partition $[-B,B]$ into at most $1+2B(u+1)/\eta$ intervals of length at most $\eta/(u+1)$, assigning endpoints to just one interval. Group the solutions by the intervals containing the $`n_j h(\beta)`$. Fix a nonempty group and put $`n_0=0`$. Make a matrix over $\mathbb C(T)$ with rows

~~~math
                       R_n(T)=(1,T^{n_1},\ldots,T^{n_u})
~~~

for these tuples. Each square minor is an integral Laurent polynomial with at most $(u+1)!=m$ monomials. Two exponents in its expansion differ by at most $\eta/h(\beta)$, since the two products choose one entry in each of the same columns. After collecting equal exponents, the independence just proved shows that a minor vanishes at $\beta$ exactly when it vanishes identically.

Thus the matrix has the same rank $r$ formally and at $\beta$. Here $1\le r\le u$ because $`c=(-1,a_1,\ldots,a_u)^{\mathsf T}`$ annihilates the specialized rows. Choose $r$ rows $L(T)$ and pivot columns $P$ with $`D(T)=\det L_P(T)`$ nonzero at $\beta$. Write $Q$ for the other columns and form

~~~math
      F_Q(T)=D(T)c_Q,\qquad
      F_P(T)=-\mathop{\mathrm{adj}}(L_P(T))L_Q(T)c_Q .
~~~

Then $L(T)F(T)=0$ and $F(\beta)=D(\beta)c$. Every row $`R_n(T)`$ lies in the span of $L(T)$, so

~~~math
                      \sum_{j=0}^u T^{n_j}F_j(T)=0                  \tag{5}
~~~

identically for all the tuples in this box. Each $`F_j`$ is nonzero and has at most $m$ monomials. For a pivot coordinate this follows by expanding the replacement column in Cramer's rule, giving at most $(u+1-r)r!\le m$ terms.

Join two indices $i,j$ when their summands in (5) share a monomial exponent. The graph is connected. Otherwise a component avoiding $0$ gives a vanishing subsum in (5), hence in (1) upon evaluation at $\beta$ and division by $D(\beta)$. Choose a spanning tree rooted at $0$. Each edge prescribes $`n_i-n_j`$ as a difference of exponents from $`F_i,F_j`$, with at most $m^2$ choices. There are at most $(u+1)^u$ trees by listing the parent of each nonroot vertex. With $`n_0=0`$ this determines every exponent. Multiplication by the number of boxes proves (2).

## Removing the height cutoff

**Corollary.** With the same hypotheses on $\beta$ and the coefficients, the number of nondegenerate integer solutions of the equation in (1) over all of $\mathbb Z^u$ is at most

~~~math
   \boxed{\displaystyle
      \left[(u+1)^3 m^4
                   \left(1+\frac{4u(u+1)m\ln m}{\eta}\right)\right]^u
        =\exp(O(u^2\ln(2u))).}                                      \tag{6}
~~~

We use the gap estimate for a [minimal signed relation](../2026-12-22/a-single-power-removes-all-short-signed-relations.md#gaps-in-a-minimal-relation), allowing repeated terms. In a vanishing sum of at most $m$ signed powers of $\beta$ with no proper nonempty vanishing subsum, the exponent diameter is at most $m\ln m/h(\beta)$. Indeed, at a gap $g$ between successive distinct exponents, divide the upper part by the power at its first exponent. This gives a nonzero algebraic integer of modulus at most $m$ under embeddings of modulus $`|\sigma(\beta)|\le1`$. At every other embedding use the negative of the normalized lower part to obtain a bound $`m|\sigma(\beta)|^{-g}`$. The norm inequality gives $g h(\beta)\le\ln m$, and there are fewer than $m$ gaps.

Consider **all** solution rows $`R_n(\beta)`$ at once. Assume the set is nonempty. Take a basis of $r$ of these rows and pivot columns $P$, with the same notation $L(T),D(T),Q$ as above. This is a basis only at $\beta$ and exists even for an infinite set of rows. For each $a\in Q$ define integral Laurent polynomials by

~~~math
       F^{(a)}_Q(T)=D(T)e_a,\qquad
       F^{(a)}_P(T)=-\mathop{\mathrm{adj}}(L_P(T))L_a(T),
~~~

where $`L_a`$ is one column and $`e_a`$ is a coordinate vector on $Q$. For every solution,

~~~math
     R_n(\beta)F^{(a)}(\beta)=0,\qquad
     \sum_{a\in Q}c_a F^{(a)}(\beta)=D(\beta)c.                       \tag{7}
~~~

The first identity follows from the basis property. For the second, both vectors belong to the specialized kernel and agree on $Q$, which determines the pivot entries.

For one $a$, expand the first identity in (7) using determinants, **before** collecting terms. The $r+1$ possible nonzero coordinates each contribute at most $r!$ terms. Thus there are at most $m$ signed terms, each of the form $`\pm\beta^{n_j+e}`$ for an offset $e$ fixed by the basis and the determinant expansion. Partition them into minimal vanishing subsums by successively removing one such subsum. Repeat for every $a$. Join distinct column indices whenever they occur together in one of these subsums for any $a$.

This graph is connected. Otherwise a component avoiding $0$ would give a zero subsum in the first identity in (7) for **each** $a$. The second identity would then give a nonempty zero subsum on the left in (1), since $D(\beta)\ne0$.

Choose a spanning tree rooted at $0$. For each oriented edge $(i,j)$ select one $a$ and two offsets $`e_i,e_j`$ witnessing the edge. There are at most $(u+1)m^2$ choices per edge. The gap estimate gives

~~~math
                   |n_i-n_j+e_i-e_j|h(\beta)\le m\ln m .
~~~

Group the solutions by their trees and edge choices. There are at most $[(u+1)^2 m^2]^u$ groups. Fix a representative $`n^*`$ in each nonempty group. Subtracting the corresponding edge differences and summing on paths of at most $u$ edges from $0$ gives

~~~math
                     |n_j-n_j^*|h(\beta)\le 2um\ln m .
~~~

The differences solve (1) with coefficients $`a_j\beta^{n_j^*}`$ and $B=2um\ln m$, retaining nondegeneracy. Bound each group by (2) and multiply to obtain (6).

## Merging two phases at a time

With the height bound in (1) one can avoid determinants altogether. Put $V=u+1$, $`m_0=4V^4`$ and $`\epsilon=(2m_0)^{-48}`$. The number of tuples is at most

~~~math
    \boxed{\displaystyle
       (1+4B/\epsilon)^u(6V^6)^{u-1}
                          =\exp(O(u\ln(2u+B))).}                      \tag{8}
~~~

Include the constant term with $`n_0=0`$ and $`a_0=-1`$, so every proper nonempty subsum of the full equation is nonzero. First we may take all coefficients in $K=\mathbb Q(\beta)$. Indeed take a $K$-linear functional on the $K$-span of the coefficients, with values in $K$, avoiding zero on all individual coefficients and all proper nonempty subsums for all the solutions being counted. This is possible since the exponent bound makes the lists finite and $K$ is infinite. Application of this functional preserves every required equality and nonvanishing.

Partition $[-B,B]$ into at most $1+4B/\epsilon$ intervals of length at most $\epsilon/2$. In each nonempty box for the $`n_j h(\beta)`$ choose as origin $`b_j`$ the smallest integer exponent in the corresponding interval after division by $h(\beta)$, with $`b_0=0`$. Absorb $`\beta^{b_j}`$ into the coefficient and put $`\delta_j=n_j-b_j`$. We count solutions of the form

~~~math
      \sum_{j\in J} A_j\beta^{\delta_j}=0,\qquad
      0\le\delta_j h(\beta)\le\epsilon/2,\qquad 0\in J,\quad\delta_0=0 .
~~~

Initially $`J=\{0,\ldots,u\}`$. At each stage the coefficients in $K$ are fixed, nonzero and common to the solutions retained, and no proper nonempty subsum vanishes.

For a uniform embedding $\sigma$ of $K$ put

~~~math
        f_j(\sigma)=\frac{\sigma(A_j)}{\max_{l\in J}|\sigma(A_l)|},
          \qquad U_d(\sigma)=\frac{\sigma(\beta^d)}{|\sigma(\beta^d)|}.
~~~

The functions $`f_j`$ have modulus at most one and $`\sum_j\mathbb E|f_j|^2\ge1`$. For any solution set $`a=\max_{j\in J}|\ln|\sigma(\beta^{\delta_j})||`$. Then $\mathbb E a\le V\epsilon$. The embedded equation gives

~~~math
       \left|\sum_{j\in J}f_j U_{\delta_j}\right|
                   \le V\min(1,e^a-1)\le 2Va .
~~~

The same modulus is at most $V$, so its mean square is at most $2V^3\epsilon\le1/2$. On expanding the square, some ordered pair $i\ne j$ must therefore satisfy

~~~math
           \left|\mathbb E f_i\overline{f_j} U_{\delta_i-\delta_j}\right|
                        \ge\frac1{2V^2}.                              \tag{9}
~~~

For this pair at most $6V^4$ distinct differences $`d=\delta_i-\delta_j`$ can satisfy (9). Indeed, for any two different candidates $d,d'$,
$`|d-d'|h(\beta)\le\epsilon`$. By (4) with $`m_0`$ in place of $m$, their unit phase vectors in $L^2$ have absolute inner product at most $1/(16V^4)$. For $L$ candidates, multiply each vector by a scalar of modulus one to align its correlation with $`\overline{f_i}f_j`$. The sum then has norm at least $L/(2V^2)$ by Cauchy–Schwarz, and squared norm at most $L+L(L-1)/(16V^4)$. This gives the asserted bound.

There are at most $6V^6$ choices of pair and difference. With one choice fixed, merge the two terms, keeping $j$ and replacing $`A_j`$ by $`A_j+A_i\beta^d`$. Reverse the pair and the difference first if needed to retain index $0$. When more than two terms remain, the merged coefficient is nonzero and the shorter equation has no proper nonempty zero subsum. Each remaining solution has at most one extension since $`\delta_i=\delta_j+d`$. With just two terms the remaining exponent is unique if it exists, since $`\delta_0=0`$ and $\beta$ is nontorsion. Thus at most $u-1$ merges suffice, proving (8) after counting boxes.

For the application to [completions of a set covered by minimal matching witnesses](how-often-a-sparse-sample-contains-a-minimal-half-matching.md#why-the-matching-gives-a-nondegenerate-equation), the gap estimate there gives $B=k\ln(k+1)$ and $u\le k$.

## A target in a prescribed rational span

Let $W\subseteq\mathbb C$ be a vector space of dimension $d\ge1$ over $\mathbb Q$. Fix $u\ge1$, nonzero complex coefficients $`a_j`$ and $B\ge0$. Count the integer tuples with

~~~math
        \sum_{j=1}^u a_j\beta^{n_j}\in W,\qquad |n_j|h(\beta)\le B,
~~~

requiring that **every** nonempty subsum, including the full sum, be nonzero. There is no bound on the rational coefficients expressing the target in a basis of $W$. Put $V=u+d$, $`m_1=16V^4`$ and $`\epsilon=(2m_1)^{-48}`$. Then the count is at most

~~~math
          \boxed{\displaystyle
             \left[(1+4B/\epsilon)\,22V^6\right]^u
                               =\exp(O(u\ln(2V+B))).}                 \tag{10}
~~~

In particular for any $d,u\le k$ and $B=k\ln(k+1)$ there are at most $(2k)^{Cu}$ signed representations with $u$ distinct sites of **all** nonzero targets in that span together, subject to the subsum condition. Indeed apply (10) for each of the $2^u$ sign choices. This applies in particular to the rational span of any list of at most $k$ old labels, with no height requirement on those labels.

As in the proof of (8), project into $K=\mathbb Q(\beta)$ by a $K$-linear functional, this time including a basis of $W$ in the domain. Preserve all the finitely many required nonzero subsums. The image of $W$ has rational dimension at most $d$. Again partition into boxes of side $\epsilon/2$ in the scaled exponents and absorb the origins into the coefficients. At any stage we have $s$ terms $`A_j\beta^{\delta_j}`$ with $`0\le\delta_j h(\beta)\le\epsilon/2`$. Their sum lies in a fixed rational space $W'\subseteq K$ of dimension at most $V-s$, and no nonempty subsum vanishes.

For a uniform embedding $\sigma$ of $K$, use $`U_l`$ as before and put

~~~math
       a(\sigma)=\frac{\epsilon}{2h(\beta)}
                         \big|\ln|\sigma(\beta)|\big|,\qquad
       D(\sigma)=e^{a(\sigma)}\max_j|\sigma(A_j)|,\qquad
       f_j(\sigma)=\frac{\sigma(A_j)}{D(\sigma)} .
~~~

In the complex $L^2$ space of embeddings, let $E$ be the complex span of the functions $\sigma\mapsto\sigma(w)/D(\sigma)$ for $w\in W'$. Thus $`\dim_{\mathbb C} E\le V-s`$. Both $E$ and the functions $`f_j`$ are fixed before the remaining offsets are chosen. Put $`v_j=f_j U_{\delta_j}`$. Since $\mathbb E a=\epsilon$ and the largest $`|f_j|`$ is $e^{-a}$ at each embedding,

~~~math
           \sum_j\|v_j\|_2^2\ge1-2\epsilon,\qquad
           \mathop{\mathrm{dist}}\left(\sum_j v_j,E\right)^2
                                             \le s^2\epsilon .         \tag{11}
~~~

For the second bound compare the sum with the embedded exact sum divided by $D$. The error per term is at most $e^{-a}(e^a-1)\le\min(1,a)$ pointwise, since $`|\ln|\sigma(\beta^{\delta_j})||\le a`$. This accounts for the extra factor $e^a$ in the normalization.

Either some two different $`v_i,v_j`$ have absolute inner product at least $1/(4V^2)$, or $`\|\sum_j v_j\|_2^2\ge3/4-2\epsilon`$. In the latter case its orthogonal projection onto $E$ has squared norm at least $1/2$ by (11). Thus for a fixed orthonormal basis of $E$, there are a $j$ and a basis element $e$ such that

~~~math
                 |\langle v_j,e\rangle|
                       \ge \frac1{s\sqrt{2\dim E}}\ge\frac1{4V^2}.
~~~

In the first case we test the difference $`\delta_i-\delta_j`$ against a fixed function of norm at most one, as in (9). In the second we test $`\delta_j`$ itself against such a function, since $`|f_j|\le1`$. For either test, (4) bounds the absolute inner products between different candidate phase vectors by $1/(64V^4)$. The aligned sum argument after (9) now gives

~~~math
                      \frac{L}{16V^4}\le 1+\frac{L-1}{64V^4},
~~~

so there are at most $22V^4$ candidates per test. There are at most $s(s-1)+s\dim E\le V^2$ tests.

For a difference, merge the two terms as before. For an individual offset, remove its term and adjoin its now fixed value to the rational span $W'$. In both cases $s$ decreases by one, the dimension condition persists, and all nonempty subsums of the remaining terms stay nonzero. Each shorter tuple has at most one extension for the given choice. At $s=0$ only the empty tuple remains. The $u$ steps and the original boxes give (10).
