# A Gram determinant upper bound on the first-bit loss

For a nontorsion algebraic unit $\alpha$ of degree $d$, let $P$ be its monic minimal polynomial and $H=\ln M(P)$. With independent fair bits define
~~~math
 X_n=\sum_{i=0}^{n-1} B_i\alpha^i,\qquad
 s_n=\mathsf H(X_n),\qquad i_n=\mathsf I(B_0;X_n),\qquad
 C_n=s_n-ni_n,\qquad h=\lim_{n\to\infty}s_n/n.
~~~
Entropies are in nats. Write $\Delta_k$ for the Gram determinant of the coefficient vectors of $P,TP,\ldots,T^{k-1}P$, with $\Delta_0=1$.

**Theorem.** At every $n>d$, with $m=n-d$,
~~~math
 0\le C_n\le s_n-nh
       \le \tfrac12\ln\Delta_m-mH+\tfrac d2\ln(5\pi e/3).                \tag{1}
~~~
The error beyond the determinant term is linear in the degree, even when $h<H$. The proof uses an overlap of exactly $d$ positions. The same overlap gives an integral basis for adding continuous noise and a covariance bound for the resulting conditional distribution.

At the [minimizing multipliers in the first-bit test](a-tauberian-test-using-only-the-first-bit-of-a-minimizing-ordinary-word.md#a-finite-experiment), (1) leads to a sufficient [integer inequality at dyadic widths](#an-integer-inequality-at-dyadic-widths) and a test on the [angular power sums of the conjugates](#an-abel-sum-of-the-conjugate-powers). The required upper bounds remain open.

## The two Gram matrices

Let $v_j$ be the coordinate column of $\alpha^j$ in the power basis of $\mathbb Z[\alpha]$, and put
~~~math
 G_n=\sum_{j=0}^{n-1}v_jv_j^{\mathsf T},\qquad D_n=\tfrac12\ln\det G_n
 \quad(n\ge d).
~~~
We use the [Gram identities and determinant bounds](../2026-12-14/one-determinant-ratio-and-one-multiplier-per-degree-cutoff.md#why-the-last-determinant-ratio-suffices)
~~~math
 \det G_n=\Delta_{n-d},\qquad
 (n-d)H\le D_n\le(n-1)H+\tfrac d2\ln n
                            -\tfrac12\ln|\mathop{\mathrm{disc}}P|.          \tag{2}
~~~
Indeed the matrix of the $v_j$ has the form $[I_d\ V]$. The columns of $(-V;I_{n-d})$ in vertical block notation give an integral basis of its kernel. So do the shifts of $P$, by monic division. Their Gram determinants agree, and $\det(I+V^{\mathsf T}V)=\det(I+VV^{\mathsf T})$ gives the identity. Multiplying the power columns by the square Vandermonde matrix of the roots gives the rows of their first $n$ powers. Hadamard's inequality gives the upper bound.

For the lower bound put $r_k=\Delta_k/\Delta_{k-1}$. By orthogonal projection, $\sqrt{r_k}$ is the minimum coefficient two-norm of $PQ$ over real monic $Q$ of degree $k-1$. This is at least $M(P)$ by Parseval and Jensen. The ratios are nonincreasing since multiplying $Q$ by $T$ leaves the norm unchanged. In particular $D_n/n\to H$ at each fixed unit.

## Joining two words with a shared power basis

Take independent length-$`n`$ words $U,V$ in power-basis coordinates at offsets zero and $m=n-d$, respectively. Write $W=U+V$, and set $N=2n-d$. The $d$ positions from $m$ through $n-1$ occur twice. Start with one copy of each of the $N$ bits. Each independent duplicate increases entropy by at most $\tfrac12\ln2$. Indeed its information in the new sum is at most its information in the sum of itself and its existing copy, since all remaining summands form independent noise. Two fair bits have sum entropy $\tfrac32\ln2$. Thus
~~~math
          \mathsf H(W)\le s_N+\tfrac d2\ln2,\qquad
          2s_n=\mathsf H(W)+\mathsf H(U\mid W).                          \tag{3}
~~~

Write $`A=4\mathop{\mathrm{Cov}}(U)`$, $`B=4\mathop{\mathrm{Cov}}(V)`$ and let $J$ be the sum of the outer products of the $d$ shared columns. Multiplication by $\alpha$ acts unimodularly on the power basis since $\alpha$ is a unit. Consequently
~~~math
 \det A=\det B=\det G_n,\qquad \det J=1,\qquad
 J\preceq A,\quad J\preceq B,\quad A+B=G_N+J .
~~~
Here $\preceq$ denotes the positive semidefinite order. Put
~~~math
 K=(A^{-1}+B^{-1})^{-1}=A-A(A+B)^{-1}A.
~~~
Then $J\preceq2K$ by inversion and
~~~math
                  \det K=\frac{\det A\det B}{\det(A+B)}
                       \le\frac{(\det G_n)^2}{\det G_N}.                 \tag{4}
~~~
The same matrix arises in the [Gaussian bound on collision probabilities at a cut](the-gaussian-bound-for-fair-binary-carries-between-consecutive-blocks.md#a-translated-endpoint-bound).

Let $Z$ be independent uniform noise in the centered fundamental parallelepiped of the shared columns. This has volume one and covariance $J/12$. The translates by the integer values of $U$ have disjoint interiors, so the conditional differential entropy of $U+Z$ given $W$ equals $\mathsf H(U\mid W)$. Subtract $A(A+B)^{-1}W$ before dropping the conditioning. The resulting vector has covariance
~~~math
              K/4+J/12\preceq5K/12.
~~~
The Gaussian maximum entropy bound and (4) give
~~~math
 \mathsf H(U\mid W)\le\tfrac d2\ln(5\pi e/6)+2D_n-D_N.
~~~
Combining with (3), the difference $F_n=s_n-D_n$ satisfies
~~~math
               2F_n\le F_{2n-d}+\tfrac d2\ln(5\pi e/3).                 \tag{5}
~~~

Conditioning on the first bit leaves a shifted and scaled shorter word, so $i_n=s_n-s_{n-1}$ with $s_0=0$. The increments decrease by data processing and tend to $h$ by averaging. This proves $0\le C_n\le s_n-nh$. Now iterate (5) along $n_j=d+2^j(n-d)$. By (2), $2^{-j}F_{n_j}\to(n-d)(h-H)$. The error in (5) receives weights $2^{-j-1}$ for $j\ge0$, of sum one. It follows that
~~~math
             s_n-nh\le D_n-(n-d)H+\tfrac d2\ln(5\pi e/3)-dh.
~~~
Dropping the last term proves (1).

## A finite ratio and its error

Define
~~~math
 \mathcal R_n(P)=\ln\frac{\Delta_m}{r_{n^2}^{\,m}}
      =\sum_{j=1}^{n^2-1}\min(j,m)\ln\frac{r_j}{r_{j+1}},
      \qquad m=n-d.
~~~
The second expression follows by telescoping from each of the first $m$ ratios down to the ratio at $n^2$. All terms are nonnegative. Since $`r_{n^2}^{\,n^2}\le\Delta_{n^2}`$, applying (2) at width $n^2+d$ gives
~~~math
 0\le \ln\Delta_m-2mH-\mathcal R_n(P)
        \le \frac m{n^2}\big(2(d-1)H+d\ln(n^2+d)\big).                 \tag{6}
~~~
Here $`|\mathop{\mathrm{disc}}P|\ge1`$. Thus (1) implies
~~~math
                 2C_n\le\mathcal R_n(P)+d\ln(5\pi e/3)
                        +O\left(\frac{d(H+\ln n)}{n}\right).
~~~
The formula uses two consecutive determinants at the late index and the single determinant at $m$. The quantity inside the logarithm in $\mathcal R_n$ is rational.

## An Abel sum of the conjugate powers

Write the conjugates of $\alpha$ as $z_i$, and put $u_i=z_i/|z_i|$ and $a_i=u_i\exp(-|\ln|z_i||)$. For a list $b=(b_1,\ldots,b_d)$ of complex numbers of modulus at most one and $0<\rho<1$, define
~~~math
          E_\rho(b)=\sum_{k\ge1}\frac{\rho^{2k}}k
                              \left|\sum_{i=1}^d b_i^k\right|^2 .
~~~
Then
~~~math
 \begin{aligned}
 \ln\Delta_m-2mH
    &\le md\ln(1/\rho)+E_\rho(a)
    \\ &\le md\ln(1/\rho)+E_\rho(u)+2dH .
 \end{aligned} \tag{7}
~~~
In particular $\rho=e^{-1/n}$ costs less than $d$ in the first term. No root separation is required.

For a monic polynomial $Q$ of degree $d$ write $\Delta_m(Q)$ for the Gram determinant of its first $m$ shifts, using the Hermitian inner product. For any vector of $m$ coefficients, viewed as a polynomial $F$, the associated quadratic form is the mean of $|QF|^2$ on the unit circle. There $|P(T)|=e^H\prod_i|T-a_i|$. Also, for $|w|\le1$,
~~~math
 |1-\rho w|^2-\rho|1-w|^2=(1-\rho)(1-\rho|w|^2)\ge0 .
~~~
Apply this with $w=a_i/T$. Comparing the quadratic forms and then their determinants gives
~~~math
 \Delta_m\le e^{2mH}\rho^{-md}\Delta_m(Q),\qquad
                      Q(T)=\prod_i(T-\rho a_i).
~~~

First suppose that the roots $b_i=\rho a_i$ are distinct. The determinant identity in (2) applied to $Q$ gives
~~~math
 \Delta_m(Q)=
 \frac{\det\left[\sum_{j=0}^{n-1} b_i^j\overline{b_l}^{\,j}\right]_{i,l}}
      {\prod_{i\lt l}|b_i-b_l|^2}.
~~~
The kernel-basis change in that identity has determinant of modulus one also for complex coefficients, by the triangular last $m$ rows of the shifts. Extending the sums in the numerator to infinity adds a positive semidefinite matrix. The Cauchy determinant formula therefore gives
~~~math
 \Delta_m(Q)\le
 \frac{\det[(1-b_i\overline{b_l})^{-1}]_{i,l}}{\prod_{i\lt l}|b_i-b_l|^2}
       =\prod_{i,l}(1-b_i\overline{b_l})^{-1}=\exp(E_\rho(a)).
~~~
The last equality follows by the absolutely convergent logarithm series. Both ends are continuous in the open unit disk, so the inequality holds also for repeated roots of $Q$. This proves the first inequality of (7).

For the second, apply the same elementary inequality with $w=\rho^2u_i\overline{u_l}$ and with the contraction factor $e^{-|\ln|z_i||-|\ln|z_l||}$ in place of $\rho$. The loss in the negative log modulus for this pair is at most $(|\ln|z_i||+|\ln|z_l||)/2$. Sum over ordered pairs and use $\sum_i|\ln|z_i||=2H$, since $\alpha$ is a unit.

## Consequences for the minimizing words

The desired growth statement is that some absolute $\delta>0$ gives at least $e^{\delta l}$ distinct sums of subsets of $1,x,\ldots,x^{l-1}$ at every sufficiently large prime $p$ and every multiplier of order at least $l=\lceil\log_2 p\rceil$.

At each sufficiently large $n$ choose an entropy-minimizing multiplier from the [finite experiment](a-tauberian-test-using-only-the-first-bit-of-a-minimizing-ordinary-word.md#a-finite-experiment). It uses primes between $2^{n^2-1}$ and $2^{n^2}$, orders at least $n^2$ and one word of length $n$. Take any unit realizing its labeled word partition as in the [proof of (4)](a-tauberian-test-using-only-the-first-bit-of-a-minimizing-ordinary-word.md#why-the-finite-minima-form-a-concave-sequence). Its polynomial $P=P_n$ can be obtained by taking any nontrivial binary difference relation, trimming initial zeros and choosing a monic irreducible factor vanishing at the multiplier. We have $d=\deg P<n$, $H<0.4$, and the chosen word has the same $s_n,i_n,C_n$ as this unit. These quantities at different $n$ can come from different units.

If the growth statement fails, $b_n=s_n/n\to0$. In this case
~~~math
                               d=o(C_n).                                 \tag{8}
~~~
Here is an elementary argument. The first $d$ powers are independent over $\mathbb Q$, so $d\ln2\le s_n$. Set $k=\lfloor1/(2b_n)\rfloor$. Eventually $k\ge1$ and $kd\le n$. Each consecutive block of $d$ powers is an integral basis. The collision probability for $k$ such consecutive blocks taken together is at most
~~~math
                  \left(4^{-k}\binom{2k}{k}\right)^d .
~~~
Indeed Fourier inversion on the character torus of $\mathbb Z[\alpha]$ gives the integral of the product of the $k$ squared moduli of the block characteristic functions. Hölder bounds it by the geometric mean of the integrals of their $`k`$th powers. Each integral is the collision probability for $k$ independent copies of its own block, as displayed by independence of the $d$ basis coordinates.

Shannon entropy dominates negative log collision probability. Using the entropy $s_{kd}$ at the same unit, we get $s_{kd}\ge(d/2)\ln k-O(d)$ by Stirling's formula. All subsequent increments through $n$ are at least $i_n$, and $`kd\,i_n\le kd b_n\le d/2`$. Hence $`C_n\ge s_{kd}-kd\,i_n`$, proving (8).

For $P=P_n$ and $\rho=e^{-1/n}$, let $T_n$ be **any one** of the four nonnegative quantities
~~~math
 \mathcal R_n(P),\qquad E_\rho(a),\qquad E_\rho(u),\qquad d\ln n .
~~~
By (1), (2), (6) and (7), $2C_n\le T_n+O(d)$. Thus if the growth statement fails, $T_n\ge(2-o(1))C_n$ by (8). The [first-bit bounds (2) and (3)](a-tauberian-test-using-only-the-first-bit-of-a-minimizing-ordinary-word.md#a-finite-experiment) now imply
~~~math
 \begin{aligned}
 \limsup_{n\to\infty}
       \frac{(\ln n)^4 T_n}{n(\ln\ln n)^3}&\ge\frac{27}{2},
 \\ \limsup_{N\to\infty}
       \frac{1}{(\ln\ln N)^4}\sum_{n=n_0}^N\frac{(\ln n)^3 T_n}{n^2}
              &\ge\frac{27}{8}.
 \end{aligned} \tag{9}
~~~
The second bound also holds for the Abel sum with factors $e^{-tn}$ and denominator $(\ln\ln(1/t))^4$ as $t\downarrow0$, by the corresponding first-bit bound. The initial finite terms disappear after normalization. In particular a strict upper bound below $27/2$ for the upper limit of $d(\ln n)^5/(n(\ln\ln n)^3)$ would suffice. The other three tests retain the dependence on the specific polynomial.

## An integer inequality at dyadic widths

At $n=2^j$ set $t_j=\lfloor\log_2 j\rfloor$ and $m=n-d$. Take all three Gram determinants at $P_n$. For the growth statement it suffices to prove that for every sufficiently large $j$ we have
~~~math
       \big(\Delta_m\Delta_{n^2-1}^{\,m}\big)^{j^4}
          \le 2^{19 n t_j^3}\Delta_{n^2}^{\,m j^4}.                     \tag{10}
~~~
To see this, suppose the growth statement fails. Inequality (10) and (8) give $`C_{2^j}\le(19\ln2/2+o(1))\,2^j t_j^3/j^4`$. The [monotonicity of the minimizing losses](a-tauberian-test-using-only-the-first-bit-of-a-minimizing-ordinary-word.md#why-the-finite-minima-form-a-concave-sequence) gives
~~~math
  \sum_{2^{j-1}\lt n\le2^j}\frac{(\ln n)^3 C_n}{n^2}
       \le(j\ln2)^3\frac{C_{2^j}}{2^j}.
~~~
Since $t_j\le\ln j/\ln2$ and $\sum_{2\le j\le J}(\ln j)^3/j\sim(\ln J)^4/4$, summing gives an upper limit of at most $19\ln2/8$ for the partial sums of $(\ln n)^3 C_n/n^2$ divided by $(\ln\ln N)^4$. Here $\ln\ln(2^J)\sim\ln J$, and the bound at $2^J$ covers intermediate widths by positivity. This contradicts the first-bit lower bound $27/16$, since $38\ln2<27$. Establishing (10) for all sufficiently large dyadic widths remains open.
