# Recording block boundaries for every binary mask

Use the notation of [the state cost of surviving every binary mask](the-state-cost-of-surviving-every-binary-mask.md). In particular $F$ is monic integral of degree $d$ with $F(0)=\pm1$, $H=\ln M(F)$, $J$ is the log shift covolume less its linear term, and

~~~math
    G_t=\sum_{0\le j\lt t}v_jv_j^{\mathsf T},\qquad
    \Phi(t)=\tfrac12\ln\det G_t=(t-d)H+J(t-d)\qquad(t\ge d).
~~~

Here $`v_j`$ is the power basis vector of $X^j$ modulo $F$. Write $A$ for multiplication by $X$, so $`v_j=A^jv_0`$ also for negative $j$.

## The increment of the determinant

Fix $L\ge d$, an integer amplitude bound $D\ge1$ and a real $u\ge1$. For every integer $`|a|\le D`$ use the matrix $`T_a(y,z)=\Pr(y-xz=a(B-B'))`$ on a common finite set $C$ containing zero in the ring or any of its images, with independent fair bits. Write $`T_w`$ for the product along a word of amplitudes. Use independent bits at different positions.

For a length-$`N`$ word $`w=(a_0,\ldots,a_{N-1})`$ define its collision entropy and periodic collision rate **in the full ring** by

~~~math
    R_N(w)=-\ln\Pr\left(\sum_{j\lt N}a_j(B_j-B'_j)v_j=0\right),
       \qquad
    h_2(w)=\lim_{k\to\infty}\frac{R_{kN}(w^k)}{kN}.
~~~

The limit exists by subadditivity, since a collision on each piece implies a collision on their concatenation. Write $`h_2=h_2(1)`$ for the all-active rate.

There exists a common state set such that for **every** nonempty word $w$,

~~~math
 \boxed{\begin{aligned}
   \ln|C|&\le J(2L)+O(d\ln(2Du)),
   \\ \frac{-\ln\rho(T_w)}{|w|}
      &\le h_2(w)+\frac{J(2L-d)-J(L-d)+O(d)}{L}
                       +O(e^{-cu^2d}).
 \end{aligned}}                                                        \tag{1}
~~~

The constants are absolute. For instance $u=\max(1,\sqrt{\ln(2L)/(cd)})$ absorbs the last error in $O(d/L)$. The amplitude bound contributes to the state cost but is absent from the rate error.

For binary masks $`R_N(w)\le R_N(1^N)`$, since adding independent summands cannot increase the squared $\ell^2$ norm of a probability law. Thus $`h_2(w)\le h_2`$, so the same upper bound with $`h_2`$ holds for the supremum over all periodic binary masks. More generally $`h_2(w)\le H`$. Indeed the [unit cube entropy bound](the-state-cost-of-surviving-every-binary-mask.md#a-short-record-even-for-very-long-words) gives $`R_N(w)\le\Phi(N)+O(d\ln(2D))`$ for $N\ge d$, and $`\Phi(N)=NH+O_F(\ln(2N))`$. To see the latter, put $A$ in complex Jordan form. Each row of the transformed matrix of the first $N$ columns has norm at most $`O_F(N^{d+1}\max(1,|\beta|)^N)`$ at eigenvalue $\beta$. Hadamard gives the upper bound, and $J\ge0$ gives the lower bound.

In the full ring every finite $C$ satisfies $`-\ln\rho(T_w)/|w|\ge h_2(w)`$. Each pair of endpoints prescribes one difference of totals on $w^k$, and the difference law is maximal at zero by Cauchy–Schwarz. Hence $`\rho(T_w)^k\le |C|e^{-R_{kN}(w^k)}`$ by the row sum bound. Thus (1) gives a two-sided approximation simultaneously for all periods there.

## The finite estimate

Let $w$ be **any** length-$`N`$ word split into $q$ consecutive blocks of lengths $`d\le L_i\le L`$. Then

~~~math
 \begin{aligned}
    -\ln T_w(0,0)
    &\le R_N(w)-\Phi(N)+\sum_{i=1}^q\Phi(L_i)
    \\ &\quad+\sum_{i=1}^{q-1}\big(\Phi(L_i+L_{i+1})-\Phi(L_i)-\Phi(L_{i+1})\big)
    \\ &\quad+O(qd+Ne^{-cu^2d}).
 \end{aligned}                                                         \tag{2}
~~~

With equal lengths $L$ the main term becomes

~~~math
      R_N(w)-\Phi(N)+\Phi(L)+(q-1)(\Phi(2L)-\Phi(L)).
~~~

For any fixed word, repeat it a growing multiple of $L$ times, apply (2) with equal lengths, and use that the spectral radius of a nonnegative matrix dominates each diagonal entry. Dividing by the repeated length, the term $-\Phi(N)/N$ tends to $-H$ and cancels the linear part of $(\Phi(2L)-\Phi(L))/L$. This proves the rate in (1).

## Recording the intermediate boundaries given a collision

Write $`M_i=A^{L_i}`$, $`G_i'=G_{L_i}`$, and let $`V_i`$ be the sum of $`a_j B_j v_j`$ in block $i$ with exponents counted from zero at its start. Write $`Y=V_1+M_1V_2+\cdots+M_1\cdots M_{q-1}V_q`$ for the full word total and $Y'$ for its independent copy. Use the law $\mathbb Q$ conditional on $Y=Y'$. Under this law the two words are independent and identically distributed **given** $Y$, with the common total weighted proportionally to the square of its original mass.

Set $`\eta_j=B_j-\mathbb E_{\mathbb Q}[B_j\mid Y]`$. For any real coefficients $`t_j`$ the [conditional moment estimate](a-quadratic-error-bound-for-truncating-neutral-carry-states.md#simultaneous-prefix-bounds-given-an-exact-collision) applied to the columns $`a_jv_j`$ gives

~~~math
   \mathbb E_{\mathbb Q}\exp\left(\sum_j t_j\eta_j\right)
    \le \mathbb E_{\mathbb Q}\exp\left(\sum_j t_j(B_j-B_j')\right)
    \le \exp\left(\tfrac12\sum_j t_j^2\right).
~~~

The first inequality is Jensen conditional on the first word and $Y$. In particular $`\mathbb E_{\mathbb Q}[\eta\eta^{\mathsf T}]\preceq I`$ by taking second moments. All subsequent entropy and moment bounds use $\mathbb Q$, averaged over the common total.

Define $`y_q=0`$ and recursively

~~~math
       r_i=D^{-1}(V_i-\mathbb E_{\mathbb Q}[V_i\mid Y])=y_{i-1}-M_i y_i .
~~~

Then $`y_0=0`$ as well. Let $Q$ denote the positive definite matrix of the quadratic form

~~~math
    \sum_{i=1}^q r_i^{\mathsf T}(G_i')^{-1}r_i
~~~

on the interior vectors $`y=(y_1,\ldots,y_{q-1})`$ with both endpoints zero. The expected value of the form is at most $qd$, since $`\mathbb E_{\mathbb Q}[r_i r_i^{\mathsf T}]\preceq G_i'`$ by the second moment estimate and $`|a_j|\le D`$. Let $W$ denote the block diagonal part of $Q$. Its blocks are

~~~math
      W_i=(G_{i+1}')^{-1}+M_i^{\mathsf T}(G_i')^{-1}M_i .
~~~

We have $Q\preceq 2W$ by the squared triangle inequality. Record the coordinatewise floors of $z=W^{1/2}y$ **jointly**. Their entropy is at most

~~~math
           \tfrac12\ln\det W-\tfrac12\ln\det Q+O(qd).                 \tag{3}
~~~

Indeed set $P=W^{-1/2}QW^{-1/2}\preceq2I$. Adding independent uniform noise on $[0,1)^{(q-1)d}$ to the floors gives a vector $U$ with $`\|U-z\|^2\le(q-1)d`$. Thus $\mathbb E[U^{\mathsf T}PU]=O(qd)$. The differential entropy of $U$ is the discrete record entropy, and comparison with the centered Gaussian of precision $P$ proves (3). For $q=1$ the boundary record is empty.

To compute $\det Q$, temporarily free $`y_0`$, keeping $`y_q=0`$. The triangular transformation from $`y_0,\ldots,y_{q-1}`$ to $`r_1,\ldots,r_q`$ has determinant one. Give the latter vectors independent centered Gaussian laws with covariances $`G_i'`$. Then $`y_0`$ has covariance $`G_N`$ by concatenation. Its density at zero, obtained by integration over the interior vectors, yields

~~~math
      \tfrac12\ln\det Q=\Phi(N)-\sum_i\Phi(L_i).
~~~

Also $`G_i'+M_iG_{i+1}'M_i^{\mathsf T}=G_{L_i+L_{i+1}}`$, hence

~~~math
      \tfrac12\ln\det W_i=\Phi(L_i+L_{i+1})-\Phi(L_i)-\Phi(L_{i+1}).
~~~

Thus (3) gives exactly the determinant terms of (2), up to $O(qd)$.

## Controlling every cut between two boundaries

Write $`G_I=\sum_{j\in I}v_jv_j^{\mathsf T}`$ for general intervals. In each block use the [exceptional prefix and suffix records](the-state-cost-of-surviving-every-binary-mask.md#a-short-record-even-for-very-long-words) at every interior cut, using block length $`L_i`$ and replacing the fixed threshold constant by $Ku$ for sufficiently large absolute $K$. Center the bits at $`\mathbb E_{\mathbb Q}[B_j\mid Y]`$. The squared coefficients in any unit projection of either normalized vector still sum to at most one. The conditional moment estimate above and the same half-net give $`\mathbb Q(\|Z\|>s)\le2\cdot5^d e^{-s^2/8}`$ for either vector $Z$. Tail integration and the exceptional symbol bound give total entropy $O(Ne^{-cu^2d})$. In particular if two records agree, at cut $t$ in that block the shifted prefix difference has norm at most $KuD\sqrt d$ after applying $`G_{[-L_i,d)}^{-1/2}`$. For the shifted suffix difference the same bound holds using $`G_{[0,L_i)}^{-1/2}`$. In both sums the exponent at position $j$ within the block is $j-t$.

On agreement of the entire record under $\mathbb Q$, the actual carries at the block boundaries are $`b_i=D(y_i-y_i')`$, since the conditional means cancel. They are integral, with $`b_0=b_q=0`$. For $0\lt i\lt q$ the common floors imply

~~~math
        b_i^{\mathsf T}W_i b_i\le D^2d .
~~~

Thus $`b_i`$ is bounded by $D\sqrt d$ in each inverse covariance norm for $`G_{[-L_i,0)}`$ and $`G_{[0,L_{i+1})}`$. At cut $t$ within block $i$, the carry equals $`A^{-t} b_{i-1}`$ minus the shifted prefix difference. It also equals $`A^{L_i-t} b_i`$ plus the shifted suffix difference. The shifted left boundary uses columns with indices in $[-2L,0)$, and the shifted right boundary uses indices in $[0,2L)$. Enlarging a column interval only decreases the inverse covariance norm. It follows that all carries lie in the two ellipsoids

~~~math
    \|G_{[-2L,d)}^{-1/2}b\|,\quad
    \|G_{[0,2L)}^{-1/2}b\|
                       \ \le\ (Ku+1)D\sqrt d .
~~~

Take as $C$ the images of the integral points of this intersection. The [volume bound (3)](the-state-cost-of-surviving-every-binary-mask.md#the-intersection-of-two-ellipsoids) gives the first line of (1). The carries give a path from zero to zero along $w$. Let $`U_1,U_2`$ denote the two combined records. Conditional independence given $Y$ and Jensen give

~~~math
   \mathbb Q(U_1=U_2)
    =\mathbb E_{\mathbb Q}\sum_s\mathbb Q(U_1=s\mid Y)^2
    \ge e^{-\mathcal H_{\mathbb Q}(U_1\mid Y)}
    \ge e^{-\mathcal H_{\mathbb Q}(U_1)}.
~~~

Multiplying by the original collision probability $`e^{-R_N(w)}`$ and applying the record bounds proves (2). One may again restrict to the strongly connected component of zero in the union of the allowed graphs.
