# The covariance bound after revealing an integer coset

We sharpen the [test with low digits revealed](a-tauberian-test-after-revealing-the-low-digits-of-the-first-half.md) in two ways.

* An upper bound uses only a positive definite matrix of size the degree. In its determinant the eigenvalues are divided by the **square** of the digit modulus before adding the identity. We also bound the determinant in terms of conjugate distances with a cutoff at the resolution of the observed word.
* A failure of growth forces a larger lower bound on the remaining conditional entropy, gaining a factor of order $\ln j$ over the pointwise comparison of hints to total ambiguity. The gain comes from summing the actual cost of all the hints on a tail.

The same lower threshold applies with a [much larger digit modulus](#allowing-many-more-hints), for instance $2^{\lfloor b^{-1/3}\rfloor}$ in place of a modulus of order $b^{-1/2}$, where $b$ is the minimizing entropy per site.

Combining these two estimates gives a [sufficient test using only the degree times the truncated discriminant loss](#a-sufficient-bound-using-only-the-truncated-loss). It requires no additional bound on the degree.

## A finite upper bound on the coset

Let $\alpha$ be an algebraic unit of degree $d\le n$, with minimal polynomial $P$. Write $v_i\in\mathbb Z^d$ for $\alpha^i$ in the power basis. Allow negative $i$ since $\alpha$ is a unit. With independent fair binary digits let $A,B$ be the vector sums on $[-n,0)$ and $[0,n)$ respectively. Set

~~~math
  M_-=\sum_{-n\le i<0}v_iv_i^{\mathsf T},\qquad
  M_+=\sum_{0\le i\lt n}v_iv_i^{\mathsf T},\qquad
  C=(M_-^{-1}+M_+^{-1})^{-1}.
~~~

Both blocks contain an integral basis. For every integer $m\ge1$ we have

~~~math
 \boxed{\displaystyle
  \mathsf H(A\mid A+B,A\bmod m)
       \le U(P,n,m)
       :=\frac d2\ln\frac{\pi e}{6}
          +\frac12\ln\det(I+3C/m^2).}                               \tag{1}
~~~

Reduction is coordinatewise. Moving the cut from $n$ to zero multiplies the original sum by a unit and permutes its residue classes. Thus (1) applies to the original cut as well. It applies in the prime-cycle test whenever the binary partition lifts. This includes the selected pairs at all sufficiently large widths, since $d\ln2\le S_{2n}$ and $S_{2n}\lt0.34n$ eventually by the [finite minimum theorem](../2026-12-18/a-tauberian-test-using-only-the-first-bit-of-a-minimizing-ordinary-word.md#why-the-finite-minima-form-a-concave-sequence).

To prove (1) take independent noise $W$ uniform on $[-m/2,m/2)^d$. Given the total and residue, the translates by the possible $A$ are disjoint up to null sets. The differential entropy of $A+W$ conditional on that observation is therefore the left side of (1) plus $d\ln m$. Subtract from $A$ its best affine prediction using the total. This does not change that conditional differential entropy. The residual covariance before adding $W$ is $C/4$, since

~~~math
       M_- - M_-(M_-+M_+)^{-1} M_- = C .
~~~

Drop the conditioning and use the Gaussian upper bound on differential entropy, which follows from nonnegativity of relative entropy to the Gaussian of equal mean and covariance. The resulting covariance is $C/4+(m^2/12)I$, giving (1).

In particular, for eigenvalues $\lambda_i$ of $C$, another upper bound is

~~~math
       \frac d2\ln(2\pi e/3)
                      +\frac12\sum_i\ln^+(\lambda_i/m^2).           \tag{2}
~~~

An eigenvalue already below $m^2$ costs at most an absolute constant in this estimate. The exact saving $U(P,n,1)-U(P,n,m)$ is a sum of nonnegative terms, with each term at least $\ln m-\frac12\ln(4/3)$ on $\lambda_i\ge m^2$.

## A distance cutoff for near coincidences

Write $H=\ln M(P)$ for the log Mahler measure and list the conjugates in any order $z_1,\ldots,z_d$. For each $i$ let $D_{i,1}\le\cdots\le D_{i,i-1}$ be the distances from $z_i$ to the earlier roots, sorted with multiplicity. Put

~~~math
    \rho_n(P)=\frac12\ln d+\frac{d-1}{d}H
        -\frac1d\sum_{i=1}^d\sum_{a=1}^{i-1}
                      \ln\max\{D_{i,a},a/(32n)\}.
~~~

We may minimize over root orders. Omitting the cutoff would use $\frac12\ln|\mathrm{disc}(P)|$ for the double sum. With the cutoff we have

~~~math
   \boxed{\displaystyle
     0\le\rho_n(P),\qquad U(P,n,m)
         \le d\rho_n(P)
             +\frac d2\ln\left(\frac{\pi e}{6}
                                 \left(1+\frac{3n}{dm^2}\right)\right).}
                                                                        \tag{3}
~~~

Thus a pair of roots arbitrarily closer than $1/(32n)$ costs no extra logarithm of its inverse separation. The cutoff increases with the number of earlier neighbors. It also applies when a group of close roots straddles the unit circle.

### A change of evaluation rows

For each $i$ put $R_i=\max(1,|z_i|)$ and

~~~math
            p_i=\prod_{a\lt i}\min(1,32nD_{i,a}/a).
~~~

Choose $r$ to be the largest $a$ with $D_{i,a}<a/(32n)$, or zero if there is none. Write $w_0=z_i$ and let $w_1,\ldots,w_r$ be the corresponding $r$ nearest earlier roots, in order of distance. On polynomials of degree below $d$ define the row

~~~math
      L_i(F)=R_i^{1-d}\left(\prod_{a=1}^r(w_0-w_a)\right)
                                  [w_0,\ldots,w_r]F ,
~~~

where the divided difference is $\sum_{a=0}^r F(w_a)/\prod_{b\ne a}(w_a-w_b)$. The coefficient on $F(z_i)$ is $R_i^{1-d}$ and the other terms use earlier evaluations. Thus the complex matrix $L$ with these rows satisfies

~~~math
        |\det L|=e^{-(d-1)H}\prod_{i,a}D_{i,a}.                       \tag{4}
~~~

Each $L_i(v_j)$ can be calculated by evaluating $X^j$ itself at the chosen nodes, including for negative exponents. We claim

~~~math
 \begin{aligned}
        |L_i(v_j)|&\le p_i &&(0\le j\lt d),
        \\ |L_i(v_j)|&\le p_i &&(0\le j\lt n,\ |z_i|\le1),
        \\ |L_i(v_{-j})|&\le p_i &&(1\le j\le n,\ |z_i|>1).
 \end{aligned}                                                       \tag{5}
~~~

This is immediate for $r=0$. Otherwise all selected nodes are at distance at most $r/(32n)$ from $z_i$. For $j\ge0$ the order-$`r`$ divided difference of $X^j$ vanishes for $j<r$ and otherwise is the sum of the $\binom jr$ monomials of degree $j-r$ in the $r+1$ nodes, each with coefficient one. For $j\ge1$ the divided difference of $X^{-j}$ is $(-1)^r/\prod_a w_a$ times the sum of the $\binom{j+r-1}r$ monomials of degree $j-1$ in the reciprocal nodes. For the first identity expand $t^r/\prod_a(1-w_at)$ in partial fractions and compare coefficients of $t^j$. The second follows by substituting reciprocal nodes in the defining sum.

For the first range in (5), $|w_a|\le R_i(1+r/(32n))$, so after the factor $R_i^{1-d}$ each monomial costs at most $e^{r/32}$. In the second range $R_i=1$ gives the same bound. In the third, $|w_a|\ge1-r/(32n)$, and the reciprocal factors cost at most $(1-r/(32n))^{-2n}\le e^{r/8}$. In all three cases

~~~math
             |L_i(v_{\pm j})|
                  \le e^{r/8}\frac{(2n)^r}{r!}\prod_{a=1}^r D_{i,a}.
~~~

For $a>r$ the factor in $p_i$ equals one. The ratio of the last bound to $p_i$ is at most

~~~math
     \left(\frac{e^{1/8}}{16}\right)^r
            \prod_{a=1}^r\max(1,32nD_{i,a}/a)
        \le \left(\frac{e^{1/8}}{16}\right)^r\frac{r^r}{r!}\le1 .
~~~

This proves (5).

### Applying the determinant bound

The first range in (5) gives $`\|L_i\|_2^2\le d p_i^2`$ since those power vectors are the coordinate basis. Also $C\preceq M_-$ and $C\preceq M_+$. Using the appropriate side at each row in (5) gives $`L_i C L_i^*\le n p_i^2`$, even when the earlier nodes used in that row are on the opposite side of the unit circle. Apply Hadamard to $`L(I+3C/m^2)L^*`$ to obtain

~~~math
           |\det L|^2\det(I+3C/m^2)
                       \le(d+3n/m^2)^d\prod_i p_i^2 .
~~~

By (4) we have $d\rho_n(P)=(d/2)\ln d+\sum_i\ln p_i-\ln|\det L|$. This proves the upper bound in (3). Hadamard applied just to $L$ proves nonnegativity.

## The tail cost of revealing the digits

Use the [dyadic experiment](a-tauberian-test-after-revealing-the-low-digits-of-the-first-half.md#one-experiment-at-each-dyadic-width), with $n=2^j$, $a_j=S_n/n$, $b=a_{j+1}$ and the selected factor $P$ of degree $d$. Write $T_j$ for the ambiguity given the total, $R_j$ for the ambiguity given also the low digits, and $r_j$ for the least ambiguity after any hint with at most $m^d$ possible values. Here $m$ is the dyadic digit modulus in that experiment. Thus

~~~math
       0\le T_j-r_j\le d\ln m,\qquad
                   r_j\le R_j\le U(P,n,m).
~~~

**Theorem.** The total normalized gain from all the hints is finite,

~~~math
                    \sum_j \frac{T_j-r_j}{S_{2n}}<\infty .           \tag{6}
~~~

If uniform growth fails, then

~~~math
    \sum_{i\ge j}\frac{r_i}{2^{i+1}}
            \ge a_j-O(a_j^{4/3}),\qquad
    \boxed{\displaystyle
     \limsup_{j\to\infty}
         \frac{j^4 r_j}{2^{j+1}(\ln j)^3}
                         \ge \frac{27}{4(\ln 2)^3}.}                 \tag{7}
~~~

This also gives the lower bound with $R_j$ or $U(P,n,m)$ in place of $r_j$.

Indeed if growth holds then [the sum of the normalized full ambiguities](a-tauberian-test-after-revealing-the-low-digits-of-the-first-half.md#why-the-logarithmic-loss-still-permits-an-exact-test) is finite. Suppose now that growth fails, so $a_j\downarrow0$ eventually. Write $I_{2n}$ for the information about the first bit at the selected pair. The [degree bound after (11)](../2026-12-18/a-degree-uniform-fourth-root-bound-by-sorting-the-rotated-shifts.md#consequences-at-small-rates) gives

~~~math
          S_{2n}-2n I_{2n}\gg d b^{-1/3}\ln(1/b).
~~~

At the same unit the next $2n$ individual entropy increments are at most $I_{2n}$ by concavity. The minimum at $4n$ is at most this unit's entropy at $4n$ by the [transfer of minima](../2026-12-18/a-tauberian-test-using-only-the-first-bit-of-a-minimizing-ordinary-word.md#why-the-finite-minima-form-a-concave-sequence). Hence $4na_{j+2}\le S_{2n}+2nI_{2n}$ and

~~~math
             \frac{d\ln m}{2n}
                  \ll a_{j+1}^{1/3}(a_{j+1}-a_{j+2}) .               \tag{8}
~~~

Here $\ln m\le\frac12\ln(1/b)$ eventually. Divide (8) by $a_{j+1}$ and sum. Each resulting term is bounded by a constant times $`\int_{a_{j+2}}^{a_{j+1}} t^{-2/3}\,dt`$. This proves (6). Summing (8) directly over the tail gives a bound $O(a_j^{4/3})$ for the cost of the hints with denominator $2n$. Since $T_j/(2n)\ge a_j-a_{j+1}$, the first bound of (7) follows.

The [unconditional entropy lower bound (7)](../2026-12-18/a-tauberian-test-using-only-the-first-bit-of-a-minimizing-ordinary-word.md#the-exact-series-and-its-error) gives

~~~math
                a_j\ge\left(\frac{9}{4(\ln2)^3}-o(1)\right)
                                      \frac{(\ln j)^3}{j^3}.
~~~

Now $\sum_{i\ge j}(\ln i)^3/i^4\sim (\ln j)^3/(3j^3)$ by integral comparison. The limsup assertion follows.

## The truncated loss must still be large

An upper bound for a single word follows from the same divided differences. If $d\le w\le n$ and $h_w$ is the entropy of an ordinary fair binary sum on the first $w$ powers of $\alpha$, then

~~~math
         h_w\le (w-d)H+d\rho_n(P)
                      +\frac d2\ln\left(\frac{\pi e}6(1+3w/d)\right).
                                                                        \tag{9}
~~~

Indeed add continuous cube noise of side one to this integer sum. Its differential entropy is $h_w$ and its covariance is $I/12+\sum_{i=0}^{w-1}v_i v_i^{\mathsf T}/4$. Use the rows of (4) with $R_i^{1-d}$ replaced by $R_i^{1-w}$. The first estimate in (5) now holds on $[0,w)$ for **all** roots by the same monomial bound, since $w\le n$. The log absolute determinant of the row matrix decreases by $(w-d)H$. Gaussian comparison and Hadamard give (9).

In the failure case, at all sufficiently late selected pairs we have

~~~math
                         \rho_n(P)\gg b^{-1/3}\ln(1/b).               \tag{10}
~~~

To see this, $H\le Cb$ for some fixed $C\ge2$ by the [collision rate lower bound (7)](../2026-12-18/an-early-return-in-one-pair-of-ordinary-binary-words.md#two-rates-with-different-degree-cutoffs). The collision rate is bounded by the normalized Shannon entropy at $2n$, and its stated lower bound is increasing with positive derivative at zero. The negative log largest atom at width $n$ is at most $S_{2n}=2nb$. Apply the [fourth root estimate (11)](../2026-12-18/a-degree-uniform-fourth-root-bound-by-sorting-the-rotated-shifts.md#consequences-at-small-rates) at width $n$ with rate parameter $Cb$. There is a width $w\le n$ with $w/d$ comparable to $b^{-4/3}\ln(1/b)$ and

~~~math
                     h_w-2wCb\gg d b^{-1/3}\ln(1/b).
~~~

In particular $w\ge d$ eventually. Apply (9), using $\ln(w/d)=O(\ln(1/b))$ and $H\le Cb$. This proves (10). Thus even after removing the extra loss due to arbitrarily close pairs, a version of the [discriminant obstruction](../2026-12-18/splitting-the-active-bits-in-an-overlap-of-two-binary-returns.md#the-remaining-upper-estimate) persists.

## A sufficient bound using only the truncated loss

In the absence of uniform growth,

~~~math
     \boxed{\displaystyle
      \limsup_{j\to\infty}
           \frac{j^4 d\rho_n(P)}{2^{j+1}(\ln j)^3}
                   \ge\frac{27}{4(\ln2)^3},\qquad n=2^j.}           \tag{11}
~~~

Write $x_j=d/(2n)$ and $u_j=(\ln j)^3/j^4$. If $x_j\rho_n(P)/u_j$ is unbounded we are done. Otherwise (10) first gives $x_j=O(u_j)$. The function $x\ln(1+3/(2x))$ is increasing on $x>0$, so from (1) and (3), even using just $m\ge1$,

~~~math
       \frac{r_j}{2n}\le x_j\rho_n(P)
                           +O\big(x_j\ln(2/x_j)\big)
                         =O\left(\frac{(\ln j)^4}{j^4}\right).
~~~

Sum on a tail and apply the first bound of (7). As $a_j\to0$, we obtain $a_j=O((\ln j)^4/j^3)$. Substituting this upper bound on $b=a_{j+1}$ into (10) gives $\rho_n(P)\gg j/(\ln j)^{1/3}$. In particular $x_j=O(u_j(\ln j)^{1/3}/j)$, so $x_j\ln(2/x_j)=o(u_j)$. The limsup in (7) now proves (11).

A strict upper bound below the constant in (11) would prove uniform growth. The geometric cutoff in (3) ensures that exceptionally close conjugate pairs alone cannot account for this lower bound through their tiny distances. Proving the sufficient upper bound remains open. The entropy comparison (6) concerns hints with $m^d$ outputs. Its proof alone does not control a larger hint alphabet based on the [longest injective block](the-list-size-beyond-the-injective-digit-block-in-one-prime-cycle.md).

## Allowing many more hints

Keep the same experiment but choose any sequence of positive integer moduli $q_j$ satisfying

~~~math
              \ln q_j=o\big(b^{-1/3}\ln(1/b)\big)
                               \quad\text{if } b\to0 .               \tag{12}
~~~

For example take $q_j=2^{\lfloor b^{-1/3}\rfloor}$. Write $R_j(q_j)$ and $r_j(q_j)$ for the corresponding entropies with low digits or arbitrary hints of at most $q_j^d$ possible values. Use also the [median list size](the-list-size-beyond-the-injective-digit-block-in-one-prime-cycle.md#the-statistic) $L_j$ and define

~~~math
                    F_j(q_j)=\ln^+(L_j/q_j^d).
~~~

For **each** of these three quantities $Y_j$, uniform growth is equivalent to convergence of $\sum_j Y_j/S_{2n}$, also equivalent to bounded Abel sums as the parameter increases to one. Moreover, if growth fails,

~~~math
    \limsup_{j\to\infty}
            \frac{j^4 Y_j}{2^{j+1}(\ln j)^3}
                       \ge \frac{27}{4(\ln2)^3}.                      \tag{13}
~~~

In particular the determinant test in (1) can use the much larger $q_j$ in place of $m$, thereby discarding more of the small eigenvalues in (2).

Set $V_j=\max(0,T_j-d\ln q_j)$. Both entropies are between $V_j$ and $T_j$. Also $F_j(q_j)=V_j+O(\sqrt n)$ by the [median list comparison](the-list-size-beyond-the-injective-digit-block-in-one-prime-cycle.md#from-entropy-to-the-median-list). The error divided by $S_{2n}$ is summable by the unconditional entropy lower bound used above, and disappears under the normalization in (13). Thus convergence under uniform growth follows from that of the total ambiguity.

If growth fails, the same degree estimate used for (8) and hypothesis (12) give

~~~math
     0\le\frac{T_j-V_j}{2n}\le \epsilon_j(a_{j+1}-a_{j+2}),
                       \qquad \epsilon_j\to0 .
~~~

Summing on a tail gives $\sum_{i\ge j} V_i/2^{i+1}\ge(1-o(1))a_j$. This proves (13) by the argument for (7). Also

~~~math
            \frac{T_j-V_j}{S_{2n}}\le
             \epsilon_j\frac{a_{j+1}-a_{j+2}}{a_{j+1}}
                    \le \epsilon_j \frac{T_{j+1}}{S_{4n}} .
~~~

The factors $T_j/S_{2n}$ are at most one by conditioning and independence of the halves. Their sum diverges by the [original test](a-tauberian-test-after-revealing-the-low-digits-of-the-first-half.md#why-the-logarithmic-loss-still-permits-an-exact-test). Summing the last inequality from any sufficiently late index shows that the partial sums removed are negligible compared with those divergent partial sums, since shifting the index contributes only a bounded endpoint error. This proves divergence for $V_j$ and hence for the three quantities. The Abel statement follows by monotone convergence.

For $\ln q_j\le b^{-1/3}/\ln(1/b)$ eventually in the failure case we can also retain absolute summability of the normalized gain in (6). Indeed $\epsilon_j\ll1/\ln^2(1/a_{j+1})$. The resulting series is bounded on the tail by a constant times the integral of $1/(t\ln^2(1/t))$ near zero, by monotonicity of that integrand for small $t$.
