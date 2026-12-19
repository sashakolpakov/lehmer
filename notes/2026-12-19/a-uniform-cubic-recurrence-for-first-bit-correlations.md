# A uniform cubic recurrence for first-bit correlations

We give a necessary recurrence for the entire row of correlations of the first posterior bit with the original bits. Its leading term uses the contracting conjugates. The next term uses those conjugates and their triple products. The error per coefficient is smaller than the cubic scale, uniformly in the degree and the position. A key step is a mean-square bound on nonlinear prediction **at every position** from a bound at the first bit.

## The recurrence

Let $\alpha$ be a nontorsion algebraic unit with log Mahler measure $H$, and write

~~~math
               \rho=1-e^{-2H},\qquad \gamma=1-\rho .
~~~

Assume $0<\rho\le 1/32$. All implied constants below are absolute. Take independent fair bits $B_i$, signs $X_i=2B_i-1$ and readings $Y_n=\sum_{i\lt n}B_i\alpha^i$. For every fixed $i\ge0$ let

~~~math
     U_i=\lim_{n\to\infty}\mathbb E[X_i\mid Y_n],\qquad
     C_{ij}=\mathbb E U_i U_j=\mathbb E U_i X_j,\qquad b_i=C_{0i}.
~~~

The limits are in $L^2$. For a real square-summable sequence $v$ write $X(v)=\sum v_iX_i$.

Let $P$ be the orthogonal projection onto the square-summable real sequences satisfying the recurrence of the minimal polynomial of $\alpha$ at every position. Put

~~~math
        u_i=Pe_i,\quad w=u_0,\quad W_i=X(u_i),\quad
        K_{ij}=P_{ij}^3,\quad L=(I-P)K(I-P).
~~~

The cube in $K$ is entrywise. We prove

~~~math
   \boxed{\displaystyle
          \sup_{i\ge0}|b_i-w_i-\tfrac23 L_{i0}|
                             \ll\rho^{7/2}.}                           \tag{1}
~~~

In particular $\sup_i |b_i-w_i|\ll\rho^3$. In the proof we obtain

~~~math
  \boxed{\displaystyle
        \tfrac23 L_{ii}\ \le\ \mathbb E (U_i-W_i)^2
                           =C_{ii}-P_{ii}\ \ll\ \rho^3
                              \qquad(i\ge0).}                           \tag{2}
~~~

To see the recurrence explicitly, let $\lambda_1,\ldots,\lambda_s$ be the conjugates of modulus below one. The complexification of the range of $P$ is spanned by the sequences $`(\lambda_j^i)_{i\ge0}`$. Indeed the recurrence has distinct nonzero roots, and any term of modulus at least one is excluded by square summability, as seen by applying the inverse Vandermonde matrix to consecutive blocks tending to zero. Thus $`w_i+\tfrac23 L_{i0}`$ is a linear combination of powers of the $\lambda_j$ and the $\lambda_j\lambda_k\lambda_l$. This uses the finite expansion of $P_{ij}$ in the two indices, then its entrywise cube. The comparison sequence in (1) obeys an exact homogeneous recurrence of order at most

~~~math
                           s+\binom{s+2}{3}.
~~~

Equation (1) controls the distance to that sequence even when its recurrence coefficients are large.

For instance, for one contracting conjugate $\lambda$ the projection is $P_{ij}=\rho\lambda^{i+j}$ and $\gamma=\lambda^2$. Then

~~~math
   b_i=\rho\lambda^i+\frac23\rho^3\frac{\gamma}{1+\gamma}
          \left(\lambda^{3i}-\frac{\lambda^i}{1+\gamma}\right)
                 +O(\rho^{7/2})\qquad(i\ge0).
~~~

Indeed $K$ is rank one, and the projection of $(\lambda^{3i})$ by $P$ is $(\lambda^i/(1+\gamma))$.

## From the first innovation to every site

Set $\mathcal A_n=\sigma(Y_n,X_n,X_{n+1},\ldots)$ and $\mathcal A=\bigcap_n\mathcal A_n$, using completed sigma fields. These fields decrease. Conditional expectations on them converge in $L^2$ by the nested projection theorem. For $n>i$ the projection of $X_i$ onto $\mathcal A_n$ is exactly its posterior given $Y_n$, so $U_i=\mathbb E[X_i\mid\mathcal A]$. Each $X(v)$ for $v$ in the range of $P$ is $\mathcal A$-measurable, since its restriction to the first $n$ positions is a linear reading of the power columns plus a constant.

Use $R$ for the right shift of sequences, and $\sigma^j F$ for the random variable $F$ applied to the signs starting at $j$. Define

~~~math
       a=e_0-w,\quad E=U_0-W_0,\quad q=C_{00}.
~~~

The [projection and shift identities](../2026-12-18/the-quadratic-coefficient-from-all-cubic-predictors.md#a-shift-identity) give

~~~math
     P_{ii}\le P_{00}=\rho,\qquad
     a_0=\|a\|^2=\gamma,\qquad
     e_i-u_i=\gamma^{-1}\sum_{j=0}^i a_{i-j}R^j a.                    \tag{3}
~~~

For the last identity compare matrix entries. The $(i,k)$ entry of $I-P$ minus its $(i-1,k-1)$ entry is $a_i a_k/\gamma$ for $i,k\ge1$, and the same formula holds with zero predecessor on either axis. Telescope along the diagonal.

The shifts of $X_0-U_0$ are pairwise orthogonal and orthogonal to every square-integrable function of $\mathcal A$. Indeed for finite $n>j$ the prediction of $X_j$ from $\mathcal A_n$ and the first $j$ bits is the shifted first-bit posterior for length $n-j$, by subtracting the known prefix and dividing by $\alpha^j$. Subtract this prediction from $X_j$. At fixed $n$ the resulting residuals are mutually orthogonal by successive conditioning and orthogonal to $\mathcal A_n$. Pass to the limit for each pair of indices. The shifts of $X_0-W_0=X(a)$ are also pairwise orthogonal, since removing any positive number of initial coordinates from $a$ gives a sequence in the range of $P$ and $a$ is orthogonal to that range.

As a result the projection of $\sigma^j X(a)$ onto $\mathcal A$ agrees with that of $\sigma^j E$. Inserting this into (3) gives the exact identity

~~~math
    U_i-W_i=\gamma^{-1}\mathbb E\left[
                  \sum_{j=0}^i a_{i-j}\sigma^j E\ \middle|\ \mathcal A
                                            \right].                   \tag{4}
~~~

To bound the right side independently of $i$ we use the cubic approximation to $E$ together with the orthogonality of the two residual families. Estimating by the sum of the absolute values of the coefficients in (4) would incur a dependence on the recurrence.

## Cubic tensors

Set

~~~math
      D_i=\sum_k(\delta_{ik}-P_{ik})u_k^{\otimes3},
                 \qquad D=D_0.
~~~

Then $L_{ij}=\langle D_i,D_j\rangle$. In particular $`\|D_i\|\le2\rho^{3/2}`$. Indeed the operator $v\mapsto\sum_k v_k u_k^{\otimes3}$ has squared norm at most $\rho^2$, by the row sum bound

~~~math
        \sum_j |K_{kj}|\le \rho\sum_j P_{kj}^2
                               =\rho P_{kk}\le \rho^2 .
~~~

Apply this to $u_i$ and bound $`\|u_i^{\otimes3}\|`$ separately.

For a symmetric square-summable tensor $A$ put

~~~math
  F_A=6\sum_{i\lt j\lt k}A_{ijk}X_iX_jX_k-2\sum_i A_{iii}X_i .
~~~

For $A$ in the tensor cube of the range of $P$ this is measurable on $\mathcal A$. It is a linear combination of products of three measurable linear readings and their first-degree corrections, obtained by subtracting each pair contraction times the third reading. The [cubic predictor calculation, especially (6a)](../2026-12-18/the-quadratic-coefficient-from-all-cubic-predictors.md#a-tensor-of-cubic-polynomials) gives

~~~math
     \mathbb E F_A^2\le 6\|A\|^2,\qquad
     \mathbb E[(U_i-W_i)F_A]=-2\langle D_i,A\rangle,\qquad
                    \|E+F_D/3\|_2^2\le 11\rho^4 .                      \tag{5}
~~~

The middle identity at arbitrary $i$ follows by replacing $U_i$ with $X_i$ in the expectation and reading off the singleton coefficients. Cauchy–Schwarz with $A=D_i$ proves the lower bound of (2). Since $W_i$ is observable and $\mathbb E W_i X_i=P_{ii}$, the equality in (2) holds as well.

## Spectra of shifted errors

Use normalized Lebesgue measure on the unit circle. For a centered random variable $G$ on the signs write $f_G$ for the nonnegative spectral density of its shifts, so for every polynomial $p(z)=\sum p_jz^j$,

~~~math
       \left\|\sum_j p_j\sigma^j G\right\|_2^2
                                   =\int |p|^2 f_G .
~~~

To construct the density, group the nonempty finite Walsh sets of the sign expansion by translation, taking representatives with minimum zero. Within each class take the power series of coefficients indexed by shift and square its boundary modulus. Sum over classes. Parseval gives $`\int f_G=\|G\|_2^2`$ and the claimed identity. The same construction for a tensor $A$ groups ordered triples by simultaneous shift and gives a density $f_A^{\rm ten}$.

By the two orthogonal families above and $E=X(a)-(X_0-U_0)$,

~~~math
                f_E\le 2\gamma+2(1-q)\le4
~~~

almost everywhere. Also $\int f_E\ll\rho^3$ by (5). Pointwise comparisons here follow directly from the grouped power series and the squared triangle inequality. In particular $f_{F_D}\le6 f_D^{\rm ten}$, since each class of three distinct indices has six orderings while the diagonal weight is four.

We need a second moment of the cubic density. Let $h_i=D_{iii}$, so $h=Ka$ and $`\|h\|_2\le\rho\|D\|\ll\rho^{5/2}`$ by the adjoint of the tensor map above. The Fourier coefficients of $f_D^{\rm ten}$ at $k\ge0$ are

~~~math
     \langle D,(R^k)^{\otimes3}D\rangle
                  =\sum_j a_j h_{j+k}.                                \tag{6}
~~~

Indeed $PR^k u_j=u_{j+k}$ since the left shift preserves the range of $P$, and all three factors of $D$ are in that range. By shift orthogonality, $a(z)=\sum_j a_jz^j$ has constant squared boundary modulus $\gamma$. This follows from uniqueness of Fourier coefficients in $L^1$. Hence the right sides of (6) are the nonnegative Fourier coefficients of $\overline a h$ of squared norm at most $`\gamma\|h\|_2^2`$. Real symmetry, Parseval and uniqueness now show

~~~math
            \|f_{F_D}\|_2\le6\|f_D^{\rm ten}\|_2\ll\rho^{5/2}.           \tag{7}
~~~

Consequently, for $G=E+F_D/3$,

~~~math
       \|f_G\|_1\ll \rho^4,\qquad \|f_G\|_2\ll 1,\qquad
                          \|f_G\|_{8/7}\ll \rho^3.                     \tag{8}
~~~

The first estimate is (5), the second follows from $f_G\le2 f_E+(2/9) f_{F_D}$, and the third follows by interpolation.

## Truncation and the uniform estimate

For $p_i(z)=\sum_{j=0}^i a_{i-j}z^j$ we have

~~~math
        \|p_i\|_{16}\ll 1,\qquad
        \|p_i-a_0 z^i\|_4\ll\rho^{1/4}.                                \tag{9}
~~~

In fact these are the norms of the first $i+1$ coefficients of $a$ and $a-a_0$ by reversing the polynomial. The untruncated $a$ is bounded by one, and $a-a_0$ is bounded by two with squared integral $\gamma-\gamma^2\le \rho$.

For completeness the truncations are bounded on every $L^{2^k}$ with $k\ge1$ by the following elementary argument. Let $\Pi$ keep the Fourier modes of index at most zero. If its bound on $L^p$ is $C_p$, take $g=\Pi f$ for a trigonometric polynomial $f$. Since $(f-g)\bar g$ has strictly positive frequencies, $\Pi(|g|^2)=\Pi(f\bar g)$. A real function is recovered from twice the real part of its nonpositive modes by subtracting the constant term, so

~~~math
       \|g\|_{2p}^2\le3C_p\|f\bar g\|_p
                              \le3C_p\|f\|_{2p}\|g\|_{2p}.
~~~

Start at $p=2$ and use density and modulation. This proves (9).

Using (7) and (9) gives

~~~math
     \int |p_i|^2 f_{F_D}
          \le 2a_0^2 \mathbb E F_D^2+
                     2\|p_i-a_0 z^i\|_4^2\|f_{F_D}\|_2
          \ll \rho^3 .
~~~

Also $`\int |p_i|^2 f_G\le\|p_i\|_{16}^2\|f_G\|_{8/7}\ll\rho^3`$ by (8). Thus $\int |p_i|^2 f_E\ll\rho^3$. Equation (4) and conditional contraction prove the upper bound of (2).

Finally $b_i-w_i=\mathbb E[(U_i-W_i)E]$, since the linear subspace has been projected out. Substitute $E=-F_D/3+G$ and use (5) and (2). The main term is $(2/3)\langle D_i,D\rangle$, and the error is at most $`\|U_i-W_i\|_2\|G\|_2\ll \rho^{7/2}`$. This proves (1).

## The strict correction in the mask inequality

Let $q(u)$ be the limiting expected squared posterior for the first sign when it is always present, other bits are retained independently with probability $u$, and the mask is observed. It exists by monotonicity in word length. Write $C_4=\sum_i w_i^4$. We get, uniformly for $0\le u\le1$,

~~~math
    \frac1{q(u)}-1
       \le u\left(\frac1q-1\right)
          -\frac{u-u^3}{q^2}
               \left(\frac23\rho^3-C_4-O(\rho^4)\right).               \tag{10}
~~~

As $C_4\le\rho^3/(2-\rho)$, the correction is at least a positive absolute constant times $(u-u^3)\rho$ for sufficiently small $\rho$. In particular it survives in arbitrarily large dimension.

Indeed the total squared norm of $U_0$ outside the singleton signs is

~~~math
        q-\sum_i b_i^2
             =q-\rho-\sum_i(b_i-w_i)^2
             =\frac23\rho^3-C_4+O(\rho^4).
~~~

The first equality uses orthogonality of $b-w$ to the range of $P$. For the second, the singleton projection of $E$ has norm $O(\rho^2)$ by (5) and $`\|h\|_2\ll\rho^{5/2}`$. Now use the [expansion in (3)](../2026-12-18/the-quadratic-coefficient-from-all-cubic-predictors.md#linear-predictions-in-an-infinite-sequence).

Among nonsingletons, all but $O(\rho^4)$ of this squared mass uses exactly three distinct noise signs, excluding the hidden sign $X_0$. To check this use (5) and note that restricting one slot of $D$ to index zero has squared norm at most $`\rho\|D\|^2`$, since evaluation there on the range of $P$ has norm $\sqrt\rho$. Apply the [masked prediction bound (2)](a-discrete-stam-inequality-for-one-bit-prediction.md#a-mask-and-the-contribution-of-interactions) to finite words, retaining a factor $u^3$ on these triples and $u$ on the remaining nonempty noise sets. Then take the $L^2$ limit to obtain (10).

## A comparison with counts in one prime cycle

Let $x$ be a root of the minimal polynomial of $\alpha$ modulo a prime $p$, put $d=[\mathbb Q(\alpha):\mathbb Q]$, and take any length $n$ satisfying

~~~math
                       d\ln n+(n-1)H<\ln p .
~~~

For the reading $\sum_{j\lt n}B_j x^j$ modulo $p$ let $V$ be the first posterior sign mean and $b_i^{(n)}=\mathbb E V X_i$ for $0\le i\lt n$. Each of these numbers is given by counting the signed imbalances of the two bits in every fiber. Then

~~~math
    \max_{0\le i\lt n}\left|b_i^{(n)}-w_i-\tfrac23 L_{i0}\right|
             \ll \rho^{7/2}+\sqrt{\frac{d\ln(2n)}n}.                   \tag{11}
~~~

Indeed a nonzero native difference would have absolute norm at most $n^d e^{(n-1)H}\lt p$, so a congruence between two words implies native equality. The [finite-width prediction estimate before (11)](../2026-12-18/a-cubic-predictor-and-an-explicit-gap-from-one-integer-cutoff.md#an-unconditional-bound-with-the-same-first-two-terms) therefore gives $\mathbb E(V-U_0)^2=\mathbb E V^2-q\ll d\ln(2n)/n$. Use Cauchy–Schwarz and (1). This includes positions approaching the far edge because only the first predictor is replaced.

These are necessary constraints on any sequence with log measure tending to zero. The recurrence and the strict mask correction do not rule out such a sequence.
