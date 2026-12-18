# The Abel trace from a conditional binary sum in one prime cycle

For two overlapping lists of powers, take the difference of two independent binary sums on each list. Condition the two differences to be equal. How often is their common value representable using only the shared positions? With several binary places at each position, the log probability measures the entire part of the principal-angle spectrum above a prescribed height. The error is summable under the weights of the [Abel trace](the-two-spectral-tails-at-a-minimum-of-binary-shift-volumes.md#an-abel-sum-of-the-powers-of-one-positive-operator).

## A finite experiment

Let $Q$ be a monic irreducible integer polynomial of a nontorsion unit $\alpha$, of degree $1\le d\le n$. Take the coefficient vectors of the first $2n$ shifts of $Q$. Let $\lambda_i$ be the squared principal cosines between the first and last $n$ shifts as in [equation (1)](the-two-spectral-tails-at-a-minimum-of-binary-shift-volumes.md#matrices-and-rates). Pad the nonzero list with zeros to length $d$. Put
~~~math
 t_i=\tfrac12\ln(1/(1-\lambda_i)),\qquad
 G=\sum_i t_i,\qquad
 \mathcal A_Q(r)=\tfrac12\sum_i\ln(1/(1-r\lambda_i)).
~~~
Choose $B$ to be the least power of two at least $`100n^2(1+\|Q\|_2)`$, using the Euclidean coefficient norm.

At a suitable prime and root $x$ of $Q$ form the ordinary binary sums on the following labeled lists, **independently even at the shared sites**.
~~~math
 \begin{array}{ll}
  2^b x^i, & 0\le i\lt n+d,\quad 0\le b<\log_2 B,
  \\ 2^b x^i, & n\le i<2n+d,\quad 0\le b<\log_2 B .
 \end{array}
~~~
Write $X,Y$ for the respective differences of two independent fair sums. For each integer $l\ge0$ let $C_l$ be the set of differences of binary sums on the shared positions $n\le i<n+d$, using $0\le b<\log_2 B+l$. Compute
~~~math
               P_l=\Pr(X\in C_l\mid X=Y),\qquad
               r_l=\frac{4^l}{1+4^l}.
~~~
Only distinct values count in the membership test, regardless of their number of representations. The probabilities are positive and nondecreasing in $l$.

**Theorem.** One prime and one $x$ suffice for all $l\ge0$. Uniformly with absolute error constants,
~~~math
 \boxed{\begin{aligned}
      -\ln P_l
          &= G-\mathcal A_Q(r_l)+O(d)
           =\sum_i(t_i-l\ln2)_++O(d),
      \\ \ln(P_l/P_0)&= \mathcal A_Q(r_l)+O(d).
 \end{aligned}}                                                       \tag{1}
~~~
The prime can be chosen by a finite search, and a common prime works for any finite list of the polynomials. In fact the proof gives (1) for the exact integer remainder calculations as well. No hypothesis on discriminants or spacing of roots is used.

## An estimate for an integer linear map

Let $A$ be a $k$ by $N$ integer matrix mapping $\mathbb Z^N$ onto $\mathbb Z^k$. Suppose its integer kernel has a basis of vectors of Euclidean norm at most $C$. Let $V$ have independent coordinates uniform on the integers $0,\ldots,B_i-1$, with $B_i\ge B\ge N^2 C$ and $B\ge1$. Put $D=\mathrm{diag}(B_i)$ and $W=AD^2 A^{\mathsf T}$. For the lower probability bound assume $W\succeq I$. Then, for an independent copy $V'$,
~~~math
      -\ln\Pr(AV=AV')=\tfrac12\ln\det W+O(k+1).                      \tag{2}
~~~

For the lower probability bound add independent uniform noise from $[0,1)^k$ to $AV$. Its differential entropy equals the discrete entropy of $AV$, and its covariance is at most $(W+I)/12\preceq W/6$. The Gaussian entropy upper bound therefore gives entropy at most $\tfrac12\ln\det W+O(k)$. The negative log collision probability is at most this entropy by Jensen.

For the upper probability bound let $\Lambda=D^{-1}\ker_{\mathbb Z} A$, in the space $E=\ker_{\mathbb R}(AD)$ of dimension $h=N-k$. Then
~~~math
              \det\Lambda=\frac{\sqrt{\det W}}{\det D}.
~~~
Indeed extend an integer kernel basis by lifts of the standard unit vectors to a basis of $\mathbb Z^N$ and apply $D^{-1}$. The projected lifts in $E^\perp$ have volume $1/\sqrt{\det W}$ by applying $AD$ there. Splitting the volume proves the identity.

Write $f(y)=\prod_i(1-|y_i|)_+$. We use
~~~math
                              \int_E f(y)\,dy\le1.                    \tag{3}
~~~
For each nonzero projection of a coordinate vector on $E$, write it as $\sqrt{a_i}v_i$ with unit $v_i$. Thus $\sum a_i v_i v_i^{\mathsf T}=I_E$ and $0<a_i\le1$. The [geometric Brascamp–Lieb inequality, Example 1.6](https://arxiv.org/abs/math/0505065) bounds the integral by
~~~math
 \prod_{a_i>0}
   \left(\int_{\mathbb R}(1-\sqrt{a_i}|t|)_+^{1/a_i}\,dt\right)^{a_i}
      =\prod_{a_i>0}\left(\frac{2\sqrt{a_i}}{1+a_i}\right)^{a_i}\le1 .
~~~
Zero projections give factors one.

For completeness the integral inequality here follows by smoothing the univariate functions $g_i(t)=(1-\sqrt{a_i}|t|)_+^{1/a_i}$ by the heat kernel of variance $2s$. Write $h_i$ for the smoothed functions evaluated at $\langle v_i,y\rangle$, $b_i$ for the first spatial logarithmic derivatives there and $F_s(y)=\prod h_i^{a_i}$. For $s>0$,
~~~math
    (\partial_s-\Delta_E)F_s
       =F_s\left(\sum_i a_i b_i^2-
                     \left\|\sum_i a_i b_i v_i\right\|^2\right)\ge0 .
~~~
The inequality uses the frame identity. Integration gives a nondecreasing integral by Gaussian decay, since the initial functions have compact support. After rescaling $`y=\sqrt{s}\,z`$, the integral tends as $s\to\infty$ to $\prod_i(\int g_i)^{a_i}$ by dominated convergence, using $\sum a_i=h$ and the frame identity for the Gaussian exponent. In detail, after rescaling each $\sqrt{s}h_i$ is bounded for $s\ge1$ by a constant depending on $g_i$ times $\exp(-\langle v_i,z\rangle^2/8)$. Fatou at $s\downarrow0$ proves the desired bound.

The centered fundamental parallelepiped of the scaled kernel basis lies inside the coordinate box of radius $\epsilon=NC/(2B)$. For $y$ in its translate about $z\in\Lambda$, the pointwise estimate
$f(z)\le(1+\epsilon)^N f(y/(1+\epsilon))$ follows one coordinate at a time. Integrate on each cell, sum, and use (3). This gives
~~~math
 \Pr(AV=AV')=\frac1{\det D}\sum_{z\in\Lambda}f(z)
          \le\frac{(1+\epsilon)^{N+h}}{\sqrt{\det W}}
          \le\frac{\mathrm e}{\sqrt{\det W}},
~~~
which proves (2).

## A finite count for each height

First work in $\mathbb Z[\alpha]$ in the integral basis $\alpha^n,\ldots,\alpha^{n+d-1}$, valid since $\alpha$ is a unit. Write $A_1,A_2$ for the two matrices of powers on the lists, each with $n+d$ columns before introducing binary places. On the shared sites both matrices contain $I_d$. Let
~~~math
       M=A_1A_1^{\mathsf T},\qquad N=A_2A_2^{\mathsf T},\qquad
       H=M^{-1}+N^{-1}.
~~~
Use the same symbols $X,Y$ for the two differences computed in this basis. For $b\ge B$ an integer let $Z_b$ be an independent difference of two uniform integer vectors in $[0,b)^d$. Define
~~~math
              J_b=\Pr(X=Y=Z_b),\qquad I=\Pr(X=Y).
~~~
The two probabilities are collision probabilities for integer maps. Use
~~~math
            \begin{pmatrix} A_1&0&-I_d\\0&A_2&-I_d\end{pmatrix}
          \quad\text{and}\quad (A_1,-A_2),
~~~
respectively, with side lengths $B$ on the original columns and $b$ on the added ones.

Each map is onto and its unscaled kernel has a basis of vectors of norm at most $`C=\max(2,\|Q\|_2)`$. Use all $n$ shifts of $Q$ on each separate block. These form the two integral kernel bases by monic division. The other $d$ vectors match the two copies of each shared basis vector, with a third copy on the added coordinates for the first map. Subtracting these matches leaves the two separate kernels. This proves the basis assertion. Both maps have at most $5n$ columns, so the chosen $B$ suffices for (2). The covariance matrices used there dominate the identity because of the shared basis.

For $v=(b/B)^2$, the determinant for the joint event is
~~~math
          B^{4d}\det M\,\det N\,\det(I_d+v H).
~~~
This follows by adding the rank-$`d`$ term $v\binom{I_d}{I_d}(I_d,I_d)$ to the block diagonal matrix before taking the determinant. The determinant for $I$ is $B^{2d}\det(M+N)$. As $\det(M+N)=\det M\det N\det H$, (2) yields
~~~math
            -\ln\frac{b^d J_b}{I}
                   =\tfrac12\ln\det(I_d+v^{-1}H^{-1})+O(d).            \tag{4}
~~~
Here $b^dJ_b/I$ is the conditional expectation of $f(X/b)$ given $X=Y$, with $f$ the product of triangular functions in $d$ coordinates. At $b=B2^l$ the event $X\in C_l$ is exactly $`\|X\|_\infty<b`$. Consequently
~~~math
                   b^dJ_b/I\le P_l\le 2^d(2b)^d J_{2b}/I .
~~~
Indeed on that event $f(X/(2b))\ge2^{-d}$. Doubling $b$ changes the determinant logarithm in (4) by at most $d\ln4$, so (4) holds with $P_l$ in place of the fraction.

## Principal angles

In the Euclidean coordinates of the word, the spans of the two sets of shifts are the kernels of the separate evaluation maps. The orthogonal projections onto these kernels, restricted and compressed to the $d$ shared sites, are $I_d-M^{-1}$ and $I_d-N^{-1}$. This follows from the projection formula $I-A_i^{\mathsf T}(A_iA_i^{\mathsf T})^{-1}A_i$. Since the two lists meet only on these sites, the nonzero squared principal cosines are the nonzero eigenvalues of
~~~math
         (I_d-M^{-1})^{1/2}(I_d-N^{-1})(I_d-M^{-1})^{1/2}.
~~~
Indeed the cross Gram matrix of orthonormal bases is the product of their shared-coordinate restrictions, one transposed.

Put $A=M^{-1}$, $D=N^{-1}$, $U=(I_d-A)^{1/2}$ and $J=A+UDU$. Thus the eigenvalues of $J$ are $1-\lambda_i$ with multiplicities. We have
~~~math
                          H/3\preceq J\preceq3H .
~~~
In fact $0\preceq A,D\preceq I_d$, and $`\|(I_d-U)z\|\le\|A^{1/2}z\|`$ by scalar comparison. The triangle inequality in either direction between $D^{1/2}z$ and $D^{1/2}Uz$, followed by squaring, proves the two bounds. Thus replacing $H$ by $J$ in (4) costs $O(d)$ uniformly. The resulting half log determinant is
~~~math
    \frac12\sum_i \ln\big(1+4^{-l}e^{2t_i}\big)
        =\sum_i(t_i-l\ln2)_+ +O(d)
        =G-\mathcal A_Q(r_l)+O(d).
~~~
The last error is exactly $(d/2)\ln(1+4^{-l})$. Taking $l=0$ and subtracting gives the second part of (1), since $\mathcal A_Q(1/2)\le(d/2)\ln2$.

## Conditional entropy of the binary digits

Use the integer coordinates of the shared basis. Under the condition $X=Y$ let
~~~math
            U_l=\lfloor X/(B2^l)\rfloor\in\mathbb Z^d,
            \qquad E_l=U_l-2U_{l+1}\in\{0,1\}^d ,
~~~
taking floors coordinatewise. Write $\mathsf H$ for Shannon entropy in nats and $\mathsf H_\infty$ for negative log maximum atom, both in this conditional law. We have
~~~math
    -\ln P_l-O(d)\ \le\ \mathsf H_\infty(U_l)
          \ \le\ \mathsf H(U_l)
          \ \le\ G-\mathcal A_Q(r_l)+O(d).                           \tag{5}
~~~
Thus for the specified large $B$ every Rényi entropy of order at least one agrees with the spectral tail to $O(d)$. All inequalities in (5) hold for **any** power of two $B\ge2$, including ordinary one-bit sums. The matching lower bound on $\mathsf H_\infty(U_l)$ in terms of the spectrum uses the chosen larger $B$. In particular there is no loss proportional to the height $l$ in this upper bound.

For the first inequality, the conditional distribution of $X$ has nonnegative Fourier transform on the $d$-torus. It is proportional to a pointwise product of two distributions of differences of independent copies, each with nonnegative transform. The function $f(\cdot/b)$ on $\mathbb Z^d$ also has nonnegative transform, since it is a multiple of the difference law used in (4). Consequently its expectation under any translate of the conditional law is maximized at zero by Fourier inversion. For $b=B2^l$, fixing $U_l$ restricts $X$ to a translate of $[0,b)^d$. Split this box into $2^d$ half-sized boxes. On each one, a translate of $f(\cdot/b)$ is at least $2^{-d}$, so the whole probability is at most $4^d b^d J_b/I\le4^d P_l$. This proves the first inequality. Conversely $C_l$ meets at most $2^d$ of the boxes defining $U_l$, so $\mathsf H_\infty(U_l)\le-\ln P_l+d\ln2$ as well.

For the upper bound we give a Fourier estimate valid for **arbitrary** linear constraints on fair bit differences. Let $\xi_i$ be independent differences of two fair bits, and let $\mathcal E$ be the event $\sum_i c_i\xi_i=0$ in any finite or finitely generated abelian group. For real $s_i$,
~~~math
        \mathbb E\left[\exp\left(\sum_i s_i\xi_i\right)\mid\mathcal E\right]
             \le\prod_i\cosh s_i\le\exp\left(\tfrac12\sum_i s_i^2\right).
~~~
Indeed integrate over the dual group, denoting the character values by $\exp(\mathrm i\theta_i)$. In the numerator before division by $\Pr(\mathcal E)$ the modulus of each factor is
~~~math
  \left|\cosh^2((s_i+\mathrm i\theta_i)/2)\right|
      = (1+\cos\theta_i)/2+(\cosh s_i-1)/2 .
~~~
Expand the product. For a subset $S$ on which the constant second term was taken, the integrated remaining factors give the probability of the zero constraint with those sites deleted. This is at most $2^{|S|}\Pr(\mathcal E)$ by requiring the deleted differences to be zero. Summation proves the estimate.

Apply it to $`\mathcal E=\{X=Y\}`$. On this event $z^{\mathsf T}X=u^{\mathsf T}X+v^{\mathsf T}Y$ whenever $u+v=z$. Symmetry and the second derivative at zero bound the conditional variance by
~~~math
    \frac{B^2-1}{3}\min_{u+v=z}
                   (u^{\mathsf T}Mu+v^{\mathsf T}Nv)
       =\frac{B^2-1}{3} z^{\mathsf T}H^{-1}z .
~~~
The prefactor sums the squares of the binary place weights. The minimum occurs at $u=M^{-1}H^{-1}z$, $v=N^{-1}H^{-1}z$.

Put $W=I_d+4^{-l}H^{-1}$. Add independent uniform $[0,1)^d$ noise to $U_l$ to form a continuous vector $V$. Its squared norm in the metric $W^{-1}$ has expectation $O(d)$. Indeed $X/b$ has conditional covariance at most $W/3$ and mean zero, and the rounding and noise change each coordinate by at most one in absolute value. The differential entropy of $W^{-1/2}V$ is $O(d)$ from above by the Gaussian upper bound and the arithmetic-geometric mean inequality. Undoing this linear map gives
~~~math
         \mathsf H(U_l)\le\tfrac12\ln\det W+O(d).
~~~
The comparison of principal angles above proves (5). For ordinary one-bit sums the proof gives this last upper bound without the large side lengths required in (2).

## Choosing one finite cyclic group

Only finitely many possible values of $X,Y$ occur in the native basis. Take $`l_*`$ large enough that all such values have maximum norm less than $`B2^{l_*}`$. Include the whole integer box $`[-B2^{l_*},B2^{l_*}]^d`$ and all those values in one list. Choose a prime and a reducing root $x$ such that reduction is injective on this finite list. Indeed each nonzero difference has nonzero integer norm. Avoid all prime divisors of those norms and take a prime admitting a root of $Q$. For several polynomials use a common splitting prime as in [the finite cyclic construction](the-two-spectral-tails-at-a-minimum-of-binary-shift-volumes.md#obtaining-the-matrices-from-one-finite-cyclic-group), avoiding the finitely many forbidden primes for all the lists. One can also exclude orders below $2n+d$ by avoiding the norms of the corresponding differences of powers from one. At $`l\le l_*`$ all tests transfer directly, and at $`l\ge l_*`$ both membership tests are automatic by inclusion. Thus (1) holds in this single finite cyclic group. The labels $U_l$ can also be read from this group by finding the unique representative of $X$ in the shared integer box in the chosen list. This selection places no upper bound on the prime.

## Consequence for the Abel sum

At the [Gram minimizer](the-two-spectral-tails-at-a-minimum-of-binary-shift-volumes.md#matrices-and-rates) with $n=2^j$, use a prime and multiplier as above and write $P_{j,l}$ for the conditional probabilities. For each finite range of $j$ the same prime suffices throughout. The number of binary places on each random step is $O(\ln(2n)+\sqrt{G_j\ln(2n)})$ by [the coefficient estimate leading to (10)](the-two-spectral-tails-at-a-minimum-of-binary-shift-volumes.md#the-two-norms-of-a-convolution-matrix). This is $O(\sqrt{n\ln(2n)})$ since $G_j\le n a_j$. With the weights of that note we obtain, uniformly in $l$,
~~~math
 \boxed{\displaystyle
   \mathcal L(r_l)=
             \sum_j\frac{\ln(P_{j,l}/P_{j,0})}{2^j a_j}+O(1).}          \tag{6}
~~~
Indeed $\sum_j d_j/(2^j a_j)<\infty$. Both sides in (6) are nondecreasing in $l$. An alternative with nonnegative conditional entropy increments is
~~~math
   \mathcal L(r_l)
    =\sum_{h=0}^{l-1}\sum_j
       \frac{\mathsf H(E_{j,h}\mid U_{j,h+1})}{2^j a_j}
       +O(1).                                                        \tag{7}
~~~
Indeed the sum over $h$ for each $j$ telescopes to $\mathsf H(U_{j,0})-\mathsf H(U_{j,l})$, since $U_{j,h}$ determines both $E_{j,h}$ and $U_{j,h+1}$ and conversely. Apply (5) only at the two ends, so the total error in (7) is independent of $l$.

At $l_j=\lceil R_j/\ln2\rceil$, (1) and [the two convergent sums (2)](the-two-spectral-tails-at-a-minimum-of-binary-shift-volumes.md#the-two-convergent-sums) give
~~~math
 \sum_j\left|
    \frac{-\ln P_{j,l_j}}{2^j a_j}-b_j
             \right|<\infty .
~~~
Here $b_j$ denotes precisely the remainder after both spectral cutoffs. Rounding the threshold costs at most $d_j\ln2$ and the omitted largest terms are summable. In particular a finite sum of the normalized negative log probabilities over all $j$ is necessary and sufficient for the desired gap. The result measures the outstanding spectrum by ordinary binary membership tests. It does not prove this last summability bound.

## A one-bit upper bound on the drop of the ordinary rates

Now use **only one binary place per site** in the two random words. Thus $B=2$, and $C_l$ still uses $1+l$ places on the shared positions. Set $u=n+d$ and write $s_m$ for negative log collision probability on the first $m$ ordinary powers of $\alpha$. With the prime chosen as above,
~~~math
  2s_u-s_{2u-d}-(l+3)d\ln2
         \ \le\ -\ln P_l
         \ \le\ G-\mathcal A_Q(r_l)+O(d).                            \tag{8}
~~~
Indeed each atom of $X$ and of $Y$ has mass at most $e^{-s_u}$ by Cauchy–Schwarz and the shift of the second block. The probability $I$ of $X=Y$ is at least $2^{-d}e^{-s_{2u-d}}$ by requiring the extra $d$ differences on the shared sites to be zero and using symmetry. Finally $|C_l|\le(2^{l+2}-1)^d$. Multiplying the two atom bounds, summing and dividing by $I$ gives the lower bound on $-\ln P_l$. The upper bound is (5). We also have $-\ln P_l\le2s_u-s_{2u-d}$ because the single shared value zero contributes $e^{-2s_u}$ to the numerator and $I\le e^{-s_{2u-d}}$. The latter follows from adding independent extra differences to a difference law maximized at zero.

In particular take the [ordinary collision minima and cutoffs](the-spectral-remainder-for-two-ordinary-binary-blocks.md#applying-the-inequality-to-binary-minimizers), writing $\tilde a_j$ for those rates, distinct from the Gram rates in (6). Use $u=\lceil m_j/2\rceil$, $n=u-d_j$, and $l_j=\lceil\tilde a_j^{-1/3}/(\ln(1/\tilde a_j)\ln2)\rceil$. Denote the resulting one-bit probability by $\tilde P_j$. For the normalized spectral remainder $Z_j$ of that note we have
~~~math
   \ln(\tilde a_{j-1}/\tilde a_j)
       \le\frac{-\ln\tilde P_j}{m_j\tilde a_j}+\epsilon_j,
   \qquad
   \frac{-\ln\tilde P_j}{m_j\tilde a_j}\le Z_j+\epsilon_j,
   \qquad
   \sum_j\epsilon_j<\infty,\quad \epsilon_j\ge0 .
~~~
The first bound uses $2s_u-s_{2u-d_j}\ge m_j(\tilde a_{j-1}-\tilde a_j)$. The errors $(l_j+3)d_j\ln2$ and the largest $k_j$ angle contributions are summable after normalization by [the error estimates for ordinary minima](the-spectral-remainder-for-two-ordinary-binary-blocks.md#proof-of-the-summable-error). In the second bound use the principal angle identity with $l_j\ln2$ at least the stated cutoff. Thus it suffices to bound the sum of these one-bit conditional costs. This implication does not require a lower bound on entropy by the spectral tail for ordinary words.
