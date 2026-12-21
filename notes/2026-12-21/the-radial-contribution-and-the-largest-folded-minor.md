# The radial contribution and the largest folded minor

Let $\alpha$ be a nontorsion algebraic unit of degree $d$, with monic minimal polynomial $P$, conjugates $`\alpha_i`$ and $H=\ln M(\alpha)\le 1/100$. Let $`S_N`$ be the natural logarithm of the number of distinct binary sums on $1,\alpha,\ldots,\alpha^{N-1}$. We refine the [count with the neutral contribution](a-uniform-count-at-all-degrees-for-binary-sums-with-neutral-conjugates.md) by retaining all radial distances and a determinant that depends on the angles.

## Statements

For a real monic polynomial $B$ of degree $d$, let $`V_B(N)`$ be the matrix of the remainders of $1,T,\ldots,T^{N-1}$ modulo $B$, with the first $d$ powers as basis. Use $N\ge d$ and put

~~~math
 \begin{aligned}
  Z_B(N)&=\sum_{|I|=d}|\det V_B(N)_I|,\qquad
  M_B(N)=\max_{|I|=d}|\det V_B(N)_I|,
  \\ F_B(N)&=\tfrac12\ln\det(V_B(N)V_B(N)^{\mathsf T}).
 \end{aligned}
~~~

Here $I$ selects columns. The sum $`Z_B(N)`$ is the volume of $`V_B(N)[0,1]^N`$. Indeed adjoining a segment increases the volume by its length times the projected volume perpendicular to it, by integration on parallel lines. Induction on dimension and the number of segments gives the formula.

Let $Q$ be the monic polynomial on the list of folded conjugates $`\xi_i`$, retaining repetitions. Set

~~~math
 \xi_i=\begin{cases}\alpha_i&|\alpha_i|\le1,
                \\ 1/\bar\alpha_i&|\alpha_i|>1,\end{cases}
 \quad u_i=|\ln|\alpha_i||,\quad b_i=\min(N,1/u_i),\quad
 R_N=\sum_i\ln(1+b_i/d),
~~~

with $`b_i=N`$ if $`u_i=0`$. Write $`\mathcal D=d\ln d-\ln|\mathop{\mathrm{disc}}P|`$ and $`\mathcal D_+=\max(0,\mathcal D)`$. All constants below are absolute unless indexed.

**Theorem.** The loss relative to volume satisfies

~~~math
 \boxed{\displaystyle
   -O(d)\le\ln Z_P(N)-S_N\le \ln M_Q(N)+O(d)
                  \le\tfrac12\mathcal D+O(d).}                         \tag{1}
~~~

For $\epsilon>0$ and $N\ge d^{1+\epsilon}$ the full radial sum occurs in the lower bound

~~~math
 \boxed{\displaystyle
          NH+R_N-O_\epsilon(d)\le S_N
          \le NH+R_N+\tfrac12\mathcal D+
              O\!\left(d\ln(2+\mathcal D_+/d)\right).}                 \tag{2}
~~~

The upper bound holds for all $N\ge d$. A lower bound at all these widths is

~~~math
  S_N\ge NH+R_N-O\!\left(d\ln\!\left(
                2+\frac{\mathcal D_+}{d(1+\ln(N/d))}\right)\right).            \tag{3}
~~~

In particular $`S_N=NH+R_N+O_C(d)`$ at all widths $N\ge d$ if $\mathcal D\le Cd$. The dependence on $\mathcal D$ is significant when $H$ is very small. For sufficiently small $H$, the [stronger lower bounds (11)–(12)](#preserving-an-earlier-excess-above-the-full-radial-term) below retain an earlier excess above $`NH+R_N`$ at every later width, without any discriminant error.

For $H\le1/400$ there is also a bound with absolute error constant and a starting width depending on the unit,

~~~math
       \boxed{\displaystyle S_N=\ln Z_P(N)+O(d)
                         \qquad(N\ge N_\alpha).}                      \tag{4}
~~~

We prove this last assertion by filling the order points in a fixed fraction of the entire zonotope. A uniform starting width $`N_\alpha\le C d`$ in (4) would force a positive measure gap, as explained below.

## Rounding in the folded frame

For the easy side of (1) add $[0,1)^d$ to each binary value in the power basis. These translates are disjoint and the first $d$ columns are the identity, so their union is in $`V_P(N)[0,2]^N`$.

Let $`V=V_P(N)`$ and form the series and lower triangular matrix

~~~math
 f(z)=\prod_{P(\beta)=0,\ |\beta|<1}
           \frac{1-z/\beta}{1-\bar\beta z}=\sum_{k\ge0} f_k z^k,
   \qquad C_{ij}=f_{i-j}\quad(0\le j\le i\lt N).
~~~

The matrix has diagonal one and real entries. Its squared column norms are at most $e^{2H}$ by Parseval, since $`|f|=e^H`$ on the circle and $P$ is a unit polynomial. The polynomial $\widetilde Q=P/f$ has constant term $P(0)$, and $T^d\widetilde Q(1/T)/P(0)=Q(T)$ by conjugation. Multiplication by $C$ carries the first $N-d$ shifts of $\widetilde Q$ exactly onto those of $P$. They span the respective kernels of $VC$ and $V$. Thus $VC$ has the row space of $`V_Q(N)J`$, where $J$ reverses the positions. The last $d$ columns of both matrices have determinant of modulus one. For $VC$ this follows from the triangular last block of $C$ and unimodularity of multiplication by $T$ modulo $P$. Hence the absolute maximal minor of $VC$ is $`M_Q(N)`$.

Write $`w_i`$ for the columns of $VC$. Choose $`c_i\ge0`$, $`\sum c_i=d`$, maximizing the determinant of $`W=\sum c_i w_i w_i^{\mathsf T}`$. This maximum is positive. Varying toward mass $d$ on position $i$ gives $`w_i^{\mathsf T}W^{-1}w_i\le1`$ by the first derivative. Cauchy–Binet gives $`\det W\le M_Q(N)^2 d^d/d!\le e^d M_Q(N)^2`$.

Use the [triangular rounding theorem (2)](../2026-12-19/a-dimension-independent-determinant-condition-for-binary-self-affine-sets.md#the-matrix-rounding-theorem) with

~~~math
              \begin{pmatrix}C&0\\ W^{-1/2}VC/100&I_d\end{pmatrix}.
~~~

The squared column norms below the diagonal are at most $`e^{2H}-1+10^{-4}<67/3200`$. At any input $(v,0)$ with $`\|v\|_\infty\le 1/32`$ the theorem gives signs $(s,s')$ whose difference from the input has inverse image of sup norm at most $50$. The last $d$ coordinates give

~~~math
               \|W^{-1/2} V(s-v)\|_\infty\le5100 .
~~~

Thus translates of $W^{1/2}[-5100,5100]^d$ centered at the sign readings cover $V[-1/32,1/32]^N$. The signs have as many distinct readings as the bits by an affine change. Comparing volumes proves the first two inequalities of (1).

## A bound independent of the exponents

For distinct points $`\xi_i`$ of the closed disk and distinct nonnegative integers $`t_j`$ one has

~~~math
           |\det(\xi_i^{t_j})|\le d^{d/2}
              \prod_{i\lt j}\frac{|\xi_i-\xi_j|}
                                {|1-\bar\xi_i\xi_j|}.                 \tag{5}
~~~

If all points are on the circle this is Hadamard. Otherwise take one interior point as variable and divide the determinant by the Blaschke factors for all other interior points. The zeros are removable. On the boundary the bound with one fewer interior point applies by induction, with the factors involving the variable of modulus one. Coincidences on the boundary follow by continuity. The maximum principle proves (5).

Divide first by the Vandermonde determinant to get a bound on the corresponding remainder minor. These minors are continuous in the coefficients of the monic polynomial, so the divided inequality extends to our folded list. Repetitions occur only in the open disk. Finally

~~~math
   |\alpha_i-\alpha_j|\le
     \max(1,|\alpha_i|)\max(1,|\alpha_j|)|1-\bar\xi_i\xi_j|.
~~~

This is equality when the two roots are on opposite sides of the circle, and otherwise follows from $`|z-w|\le |1-\bar z w|`$ in the disk. We have proved

~~~math
 \ln M_Q(N)\le \tfrac d2\ln d-\sum_{i\lt j}\ln|1-\bar\xi_i\xi_j|
                         \le\tfrac12\mathcal D+(d-1)H,
~~~

finishing (1).

## Retaining the radial factors

Write $`E(N)=F_P(N)-(N-d)H`$. For any real monic $B$ the number $`F_B(N)`$ is also the log volume of the first $N-d$ coefficient shifts of $B$. Indeed the shift rows and the remainder rows span orthogonal complements, so complementary maximal minors agree in absolute value up to a common factor. This follows by completing orthonormal bases of the two spaces to an orthogonal matrix. The factor is one by the first $d$ remainder columns and the last $N-d$ shift columns. Now $`|Q|=e^{-H}|P|`$ on the circle, whence $`F_Q(N)=E(N)`$ by Parseval for the shift Gram matrices.

For $B=P,Q$ put $`h_P=H`$ and $`h_Q=0`$. For any $1\le r\le N$ we show

~~~math
   \ln M_B(N)\le F_B(N+r)-(r-1)h_B-\tfrac12 R_N+
                             \tfrac d2\ln(N/r)+O(d).                 \tag{6}
~~~

Let $A$ act by $T$ modulo $B$ and let $U$ be a maximizing square submatrix of $`V_B(N)`$. Each power occurs at most $d$ times, counted by exponent, in the columns of $A^t U$ for $`0\le t<r`$. Consequently

~~~math
   d V_B(N+r)V_B(N+r)^*
                \succeq\sum_{t\lt r} A^t U U^* (A^*)^t .
~~~

Conjugate the inequality by $U^{-1}$ and triangularize $U^{-1}AU$ unitarily with diagonal $`\lambda_i`$. For the resulting triangular matrix $`T_0`$ use Cauchy–Binet on $`[I,T_0,\ldots,T_0^{r-1}]`$. Retain just those minors selecting, for each $i$, column $i$ from the power with exponent $`t_i`$ chosen independently. Each determinant has modulus $`\prod_i|\lambda_i|^{t_i}`$ by triangularity. Thus

~~~math
  d^d e^{2F_B(N+r)}\ge M_B(N)^2
                       \prod_i\sum_{t\lt r}|\lambda_i|^{2t}.
~~~

The roots may be ordered so that $`|\ln|\lambda_i||=u_i`$. Each geometric sum is at least an absolute constant times $`\max(1,|\lambda_i|)^{2(r-1)}\min(r,1/u_i)`$ by summing from the larger end. Here $`\min(r,1/u_i)\ge (r/N)b_i`$. Also

~~~math
     R_N-\sum_i\ln(b_i/d)=\sum_i\ln(1+d/b_i)
          \le d^2/N+d\sum_i u_i\le d+2dH .
~~~

This proves (6). Since $`Z_P(N)M_P(N)\ge e^{2F_P(N)}`$ by Cauchy–Binet, (1) and (6) yield

~~~math
        S_N\ge NH+R_N-2(E(N+r)-E(N))-d\ln(N/r)-O(d).                            \tag{7}
~~~

By evaluating the remainder columns at the conjugates and applying Hadamard to the rows,

~~~math
   F_P(N)+\tfrac12\ln|\mathop{\mathrm{disc}}P|
             \le (N-1)H+\tfrac d2\ln N,
 \qquad E(N)\le\tfrac d2\ln(N/d)+\tfrac12\mathcal D+(d-1)H .          \tag{8}
~~~

Apply the [width comparison (6)–(7)](../2026-12-18/a-tauberian-cutoff-for-the-angular-frequencies-of-the-gram-determinant.md#comparing-widths-with-no-accumulated-degree-error) at numbers of shifts $k=N-d$ and $n=k+r$. Suppose $k\ge A d$ with $A$ sufficiently large. The variational maximum there at $k$ is between $E(N)$ and $E(N)+d/2$, and the energy in (6) of that proof is at most twice this maximum. The possible increase in the variational maximum is at most $`r\bar h_k`$ by (7) there. Thus, with $`L=1+\mathcal D_+/(d(1+\ln(N/d)))`$,

~~~math
 E(N+r)-E(N)\ll d+\frac{r}{N}\frac{E(N)+d}{\ln(N/d)}
               \ll d+\frac rN\, dL .
~~~

Take $r=\lceil N/L\rceil$. Since $L\le1+\ln d\le N$, the increment is $O(d)$, and $d\ln(N/r)\le d\ln L$. For smaller $N$ the claimed lower bound (3) is trivial since $`NH+R_N=O(d)`$. Equations (7) and (8) prove (3), and $`\mathcal D_+\le d\ln d`$ by integrality gives the lower bound in (2).

## An upper bound with the radial factors

Group the $`b_i`$ by $`l=\lfloor\log_2 b_i\rfloor`$, writing $`p_l`$ for the proportion in group $l$. Put $`a_t=\min(t,N-1-t)`$ and

~~~math
       w_t=\sum_l p_l\,2^{-l}\exp(-a_t/2^{l+1})
                   \qquad(0\le t\lt N).
~~~

Then $`\sum_t w_t=O(1)`$ by geometric summation since $`b_i\ge1`$. With $`v_t`$ the columns of $`V_P(N)`$, weighted Cauchy–Schwarz followed by Cauchy–Binet gives

~~~math
  Z_P(N)^2\le
       \frac{(\sum_t w_t)^d}{d!}
             \det\!\left(\sum_t v_t v_t^*/w_t\right).
~~~

For an index $i$ in group $l$ the corresponding squared row norm after evaluation is at most

~~~math
  \sum_{t\lt N}\frac{|\alpha_i|^{2t}}{w_t}
         \ll \max(1,|\alpha_i|)^{2(N-1)} b_i^2/p_l .
~~~

Indeed for $`u_i\ge 1/N`$ the ratio after factoring out the maximal power is bounded termwise by $`(b_i/p_l)e^{-a_t/b_i}`$. For $`u_i<1/N`$ use $`b_i=N`$ and $`w_t\gg p_l/N`$. Evaluating multiplies the Gram determinant by $`|\mathop{\mathrm{disc}}P|`$. Thus Hadamard, $\ln(d!)\ge d\ln d-d$, and (1) give

~~~math
       S_N\le NH+R_N+\tfrac12\mathcal D+
                        \tfrac d2\sum_l p_l\ln(1/p_l)+O(d).           \tag{9}
~~~

We bound the entropy in (9) with a refinement of the [disjoint pair argument (3)](a-uniform-count-at-all-degrees-for-binary-sums-with-neutral-conjugates.md#the-cost-of-close-pairs). Let $B$ be the monic least common multiple of $P$ and its monic reciprocal, with $D=\deg B$. Its discriminant has modulus at least $`|\mathop{\mathrm{disc}}P|^{D/d}`$, by the product formula for discriminants and the nonzero integral resultant in the case of two distinct factors. Its log measure is at most $2H$. Pair each nonneutral root $z$ with $z'=1/\bar z$. For every pair with $`D|z-z'|<1`$ replace the row of $z$ in the Vandermonde by its difference from the row of $z'$. Its norm is at most

~~~math
 D^{1/2}D|z-z'|
          \big(\max(1,|z|)\max(1,|z'|)\big)^{D-1}.
~~~

For this estimate we may choose $`|z|>1`$, so the unchanged row of $z'$ has norm at most $\sqrt D$. Using the ordinary bound on all other rows gives

~~~math
 \sum_{\rm pairs}\ln^+\frac1{D|z-z'|}
    \le\tfrac D2\ln D-\tfrac D{2d}\ln|\mathop{\mathrm{disc}}P|+2DH
    \ll d+\mathcal D_+ .
~~~

Since $`|z-z'|\asymp |\ln|z||`$ and each pair represents at most two original roots,

~~~math
      \sum_{u_i>0}\ln^+(b_i/d)\ll d+\mathcal D_+ .
~~~

Also $`\sum_i\ln^+(d/b_i)\le d+2dH`$ as in (6). Replace the group label of each neutral root by $`\lfloor\log_2 d\rfloor`$ and record a single additional binary flag for neutrality. The original label can be recovered because every neutral root had label $`\lfloor\log_2 N\rfloor`$. The modified label has mean absolute deviation about $`\lfloor\log_2 d\rfloor`$ at most $`C(1+\mathcal D_+/d)`$. Comparison with probabilities proportional to $`\exp(-|l-\lfloor\log_2 d\rfloor|/(1+\mathcal D_+/d))`$ by nonnegativity of relative entropy bounds its entropy by $`\ln(1+\mathcal D_+/d)+O(1)`$. The flag costs at most $\ln 2$. This proves (2).

## Filling an absolute fraction of the full zonotope

We prove (4) under $H\le1/400$. Work in $\mathcal O=\mathbb Z[\alpha]$ and the associated real embedding space, with a complex coordinate for each conjugate pair. Center the interval at zero, using consecutive exponents $I=[-L,R]\cap\mathbb Z$, $`|L-R|\le1`$, $L+R+1=N$. This change multiplies the original readings by a unit, preserving the order and volumes in the power basis. We claim that for all sufficiently large $N$ every point of $\mathcal O$ in

~~~math
      \left\{\sum_{i\in I}v_i\alpha^i:
                       |v_i-\tfrac12|\le1/128\right\}                \tag{10}
~~~

is a binary sum on $I$. The width at which this holds can depend on $\alpha$.

First suppose $\gamma=\alpha^2$ has the same degree as $\alpha$. Its log measure is $2H\le1/200$. Two properties will be used on each parity.

* On a centered interval of powers of $\gamma$ every real input with coefficients $`|v_i-1/2|\le1/64`$ can be approximated by a binary word to a bounded error in all embeddings. The bound depends only on $\gamma$. This is the [one-sided rounding calculation](../2026-12-19/every-compatible-order-point-and-ideal-class-at-a-fixed-binary-cardinality.md#a-bounded-approximation-at-all-embeddings) applied on both halves to the given coefficients. In detail, on $0,\ldots,R'$ reverse the input signs $`2v_i-1`$. Use the product $f$ from the rounding proof above for the inverse expanding conjugates of $\gamma$, multiplied by $`\prod_\mu(1-z/\mu)/(1-rz/\mu)`$ over inverse neutral conjugates. For $`r<1`$ close enough to one its boundary sup norm is at most $e^{2H}(2/(1+r))^d$, so triangular rounding applies. With this series $`f_1`$ the sign error is the truncation of $`f_1(z)\sum u_j z^j`$ with $`|u_j|\le50`$. For every inverse expanding or neutral conjugate $\xi$, the series $`f_1(z)/(1-z/\xi)`$ is absolutely summable. The coefficient of degree $R'$ after multiplication by $`\sum u_j z^j`$ bounds the reversed error evaluated with weights $\xi^{i-R'}$. At contracting coordinates boundedness follows by geometric summation. The other half uses $\gamma^{-1}$ and a fixed shift. This calculation includes the case with no neutral conjugates.
* The finite binary sums on all integer powers of $\gamma$ contain a translate of every prescribed finite subset of $\mathbb Z[\gamma]$. In the hyperbolic case this follows by projecting the [thickness theorem](../2026-12-20/thickness-and-full-density-for-hyperbolic-units.md#statements) off the count coordinate. When a neutral conjugate is present, use the [ternary correction result](../2026-12-19/every-compatible-order-point-and-ideal-class-at-a-fixed-binary-cardinality.md#every-integer-correction-can-be-made-outside-a-prescribed-interval) for $\gamma$. Represent the prescribed elements on disjoint finite sets with coefficients $0,\pm1$. Place a baseline bit one exactly at the negative entries. Flipping the nonzero entries of any one representation adds its value.

We also use the fact that the centered real images of coefficient boxes on powers of $\gamma$ with any fixed positive radius contain arbitrarily large balls as both endpoints recede. For a nonzero real functional $\ell$ the sum $`\sum_{j\in\mathbb Z}|\ell(\gamma^j)|`$ diverges. Otherwise the readings on every block of $d$ consecutive powers would tend to zero at both ends, forcing each coefficient times its geometric sequence to tend to zero at both ends by the invertible Vandermonde matrix. This is impossible for a nonzero coefficient. The support functions on the compact sphere thus tend uniformly to infinity by monotonicity, proving the assertion.

Let $`L_1=\alpha\mathbb Z[\gamma]`$, a full sublattice of $\mathcal O$. Fix finitely many even sites on which bits can represent every element of $`\mathcal O/L_1`$. Indeed $`\mathcal O=\mathbb Z[\gamma]+L_1`$ as additive groups, and powers of $\gamma$ recur periodically modulo $`L_1`$ since it acts invertibly there. Replacing those bits after rounding incurs only a fixed error. The even rounding error plus this replacement error is bounded by some $`C_\alpha`$ independent of the width.

Apply the second property on the odd sites, multiplying by $\alpha$, to the finite set of points of $`L_1`$ of norm at most $`C_\alpha`$, including zero. Thus fixed odd sites admit a baseline choice of bits from which any of these corrections is possible. This choice precedes the following approximation.

Given an order point as in (10), round its odd coefficients by the first property and then impose the odd baseline on the fixed sites. The resulting error is bounded independently of $N$, though it may depend on those sites. For large enough $N$ absorb this error by changing the real even coefficients by at most $1/128$, using the ball assertion. The even real input now lies within $1/64$ of the midpoint in every coefficient. Round it by the first property and replace the fixed even bits so the remaining error lies in $`L_1`$. Its norm is at most $`C_\alpha`$. The permitted change to the odd baseline finishes the representation. The bound $`C_\alpha`$ used to select the baseline is independent of the error from imposing it.

If $\gamma$ has smaller degree, then $[\mathbb Q(\alpha):\mathbb Q(\gamma)]=2$, $\ln M(\gamma)=H$, and $\mathcal O=\mathbb Z[\gamma]\oplus\alpha\mathbb Z[\gamma]$. The real spaces split by the same direct sum after tensoring with $\mathbb R$. Each parity of the input in (10) gives an order point in its respective summand. Apply induction on degree to both intervals, translating them by powers of $\gamma$ as necessary. This proves (10) with the same absolute radius.

To count the points, shrink the coefficient radius in (10) to $1/256$. For large $N$ the difference in radii supplies a centered zonotope containing a fixed bounded fundamental parallelepiped of $\mathcal O$ and its negative, by the ball argument applied to $\alpha$. Hence the smaller body is covered by cells at order points of (10). In the original power basis its volume is $`128^{-d}Z_P(N)`$, and the cells have volume one. This proves (4).

## What a uniform width would imply

At a sufficiently small positive $H$, the [angular lower bound (10)](../2026-12-18/a-tauberian-cutoff-for-the-angular-frequencies-of-the-gram-determinant.md#a-necessary-signal-below-the-degree) and the upper comparison (2) there give $E((A+1)d)\gg dH^{-1/3}$ for an absolute integer $A$. The same lower bound holds at any larger width by monotonicity. We have $`\ln Z_P(N)\ge F_P(N)`$ by the comparison of the one-norm and two-norm of the minors. Thus at any fixed ratio $N/d\ge A+1$, (4) would contradict $`S_N\le N\ln 2`$ as $H\to0$ if its starting width were always at most this $N$. More generally, along a sequence with $H\to0$, an absolute-error estimate (4) forces $`N_\alpha\gg d H^{-1/3}`$. There is no estimate here on the size of the odd correction set that gives the required uniformity.

## Preserving an earlier excess above the full radial term

There is an absolute $`H_0>0`$ such that, whenever $`0<H\le H_0`$, at **every** pair of widths $d\le l\le N$,

~~~math
 \boxed{\displaystyle
       S_N\ge NH+R_N+S_l-lH-O\!\left(d\ln(2+l/d)\right).}              \tag{11}
~~~

In particular the lower bound in (2) now holds at every width for sufficiently small $H$, by taking $l=d$. Much more is available as $H\to0$. With

~~~math
           X=dH^{-1/3}\ln(1/H),\qquad
           c_*=\frac1{2\cdot12^{1/3}},
~~~

the [explicit fourth root estimate (3)](an-explicit-fourth-root-constant-at-every-degree.md) at $`l=\lceil(c_*/3)X/H\rceil`$ gives, uniformly,

~~~math
 \boxed{\displaystyle
        S_N\ge NH+R_N+(c_*-o(1))X
                      \qquad (N\ge(c_*/3)X/H).}                      \tag{12}
~~~

Indeed $d\ln(2+l/d)=O(d\ln(1/H))=o(X)$. There is no restriction comparing $\ln d$ with $\ln(1/H)$.

### Changing the last signs after rounding

We first show, for every $1\le m\le N$ and $H\le1/100$,

~~~math
      S_N\ge\ln Z_P(N)-\ln M_Q(N)+S_m-mH-O(d\ln(2+m/d)).              \tag{13}
~~~

Use the notation from the proof of (1). Every point $z$ of $V[-1/32,1/32]^N$ lies within $K=W^{1/2}[-5100,5100]^d$ of a sign reading. Replace its last $m$ signs by all possible words. This produces $`e^{S_m}`$ distinct full readings since multiplying by $\alpha^{N-m}$ is injective. Each lies in $z+K+T[-2,2]^m$, with $T$ the last $m$ columns of $V$. Integrating the number of such readings over $z$ gives

~~~math
        e^{S_m}16^{-d}Z_P(N)\le e^{S_N}
                       \mathop{\mathrm{vol}}(K+T[-2,2]^m).
~~~

Let $U$ consist of the last $m$ columns of $VC$. Then $`T=U C_m^{-1}`$ where $`C_m`$ is the $m$ by $m$ triangular convolution with $f$. Its determinant is one and its operator norm is at most $e^H$ by multiplication on the unit circle and truncation. Every product of any number of singular values of $`C_m^{-1}`$ is therefore at most $e^{mH}$, by taking the complementary product for $`C_m`$. The same bound holds for the block diagonal map with an identity block appended. Consequently

~~~math
 \begin{aligned}
 \det(W+TT^{\mathsf T})^{1/2}
     &\le e^{mH}\det(W+UU^{\mathsf T})^{1/2}
     \\ &\le e^{mH} M_Q(N)\left(\frac{(d+m)^d}{d!}\right)^{1/2}.
 \end{aligned}
~~~

The first inequality applies the block diagonal map to the rows of $[W^{1/2},U]$ and bounds the change of their volume. The second uses Cauchy–Binet with the weights $`c_i`$ increased by one on the last $m$ sites, giving total weight $d+m$. By the zonotope formula and Cauchy–Schwarz the required volume is at most

~~~math
    10200^d\binom{d+m}{d}^{1/2}\det(W+TT^{\mathsf T})^{1/2}.
~~~

These bounds prove (13). The term $mH$ uses just the determinant and operator norm of the short convolution, regardless of how large the entries of its inverse may be.

### Finding a width with controlled increments

Fix a sufficiently small absolute $\tau>0$. Suppose $m\ge d$, $`S_m\le\tau m`$ and $N\ge8m$. The negative log collision probability of the ordinary binary reading at $m$ is at most $`S_m`$. The [ordinary collision estimate (1)](a-quadratic-bound-for-the-cost-of-binary-collisions-at-every-order.md#the-ordinary-cost-and-the-cost-of-higher-derivatives) with defining polynomial $P$ supplies a monic multiple $G$ of $P$ of degree $D$ such that

~~~math
         D\le m/5,\qquad
         E_G(m-D)\ll m ,
~~~

where $`E_G(v)`$ denotes the log volume of the first $v$ shifts of $G$ minus $v\ln M(G)$. Indeed the parameter $t$ there is at most $\tau$, $\ln M(G)\ll t$ and the relative error on $`E_G(m-D)`$ is less than $1/2$ for sufficiently small $\tau$. The remaining error is $O(mt)$, so $`E_G(m-D)\ll mt`$ and $D\ln(1/t)\ll mt$.

Apply the [factor increment estimate (1)](../2026-12-18/the-gram-increments-of-every-factor-from-one-short-block.md) at $k=m-D\ge4D$ to $P\mid G$. Since $N-d\ge4k$, our function $E$ satisfies

~~~math
                     E(N+r)-E(N)\ll r m/N
                               \qquad(1\le r\le N).
~~~

Here $E(N)$ counts $N-d$ shifts, as in (7). The proof of (7) bounds $`\ln Z_P(N)-\ln M_Q(N)`$ itself from below by its right side. Take $r=\lceil Nd/m\rceil$ there. The increment costs $O(d)$ and $d\ln(N/r)\le d\ln(m/d)$. Using (13) gives

~~~math
          S_N\ge NH+R_N+S_m-mH-O(d\ln(2+m/d)).                       \tag{14}
~~~

### Removing the smallness hypothesis at the earlier width

Take $`H_0\le\min(1/100,\tau/32)`$. We use the [earlier preservation inequality (2)](../2026-12-19/an-additive-gain-over-the-full-measure-term-at-every-later-binary-width.md#preserving-the-earlier-support),

~~~math
             S_v-vH\ge S_l-lH-d\ln64\qquad(v\ge l).
~~~

If $N\le C l$ for a fixed large absolute $C$, then $`R_N\le d\ln(1+C l/d)`$, so (11) follows immediately. Otherwise consider $l,2l,4l,\ldots$ up to $N/8$.

If there is a first such $m$ with $`S_m\le\tau m`$, apply (14). For $m\le C l$ the earlier preservation inequality proves (11). For $m>C l$ use $`S_m\ge S_{m/2}>\tau m/2`$. Since $m/d>C$, taking $C$ sufficiently large bounds the error in (14) by $\tau m/8$ and $`S_l\le l\ln2`$ by $\tau m/8$. This also proves (11).

If no such $m$ exists, the last width in the list is greater than $N/16$. Thus $`S_N>\tau N/16`$, whereas $NH\le\tau N/32$. The remaining terms $`R_N+S_l`$ are at most $d\ln(1+N/d)+l\ln2$, at most $\tau N/32$ for sufficiently large $C$ since $N/d\ge N/l>C$. This finishes the proof.
