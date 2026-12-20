# Reading folded root moments from a compressed shift

Let $\alpha$ be a nontorsion algebraic unit of degree $d$. Let $v_i$ be the column of $\alpha^i$ in the power basis, starting with $v_0$ for one. For $N\ge 4d$ put

~~~math
    Z=Z_\alpha(N)=\sum_{0\le i_1<\cdots\lt i_d\lt N}
                              |\det(v_{i_1},\ldots,v_{i_d})|,
    \qquad b=\frac{\ln Z}{N}.
~~~

Use the forward shift $S e_i=e_{i+1}$ on $N$ sites, sending the last vector to zero. Set

~~~math
    G=\sum_{i\lt N}v_i v_i^{\mathsf T},\qquad
    a_i=G^{-1/2}v_i,\qquad W_0=(a_i^{\mathsf T})_{i\lt N},
    \qquad Y=W_0^{\mathsf T}S W_0.
~~~

Thus $W_0$ has orthonormal columns. Its image is the orthogonal complement of the coefficient vectors of all polynomial relations of length $N$. The matrix $Y$ is the compression of the shift to that space.

Write $H=\ln M(\alpha)$. For the conjugates $\alpha_j$ put

~~~math
   z_j=\begin{cases}
      \alpha_j & |\alpha_j|\le1,
      \\ 1/\overline{\alpha_j}& |\alpha_j|>1,
   \end{cases}
   \qquad s_l=\sum_{j=1}^d z_j^l .
~~~

These moments are real. We give two comparisons, using powers of a compression and compressions of powers.

## The estimate for powers of the compression

Assume $b$ sufficiently small. For $K\ge1$ set $w_l=1-l/(K+1)$ for $1\le l\le K$. For every integer $p>K$,

~~~math
  \boxed{\displaystyle
    \frac1p\sum_{j=0}^{p-1}\left|
       \mathop{\mathrm{Re}}\sum_{l=1}^K
        \frac{w_l}{l}\big(s_l-\mathop{\mathrm{tr}}Y^l\big)
                                  e^{2\pi\mathrm i lj/p}\right|
                        \ll\sqrt b .}                                  \tag{1}
~~~

The same bound holds for the circle integral, even before Fejér averaging in the sense of the logarithms below. No factor depending on $d$ or $K$ is needed.

In particular, with absolute constants $A,B_0$ sufficiently large take

~~~math
        k=A d,\qquad K=\lceil B_0 d b^{1/3}\rceil .
~~~

For every $p>2K$ we obtain

~~~math
 \boxed{\begin{aligned}
      \frac1p\sum_{j=0}^{p-1}\left|
            \mathop{\mathrm{Re}}\sum_{l=1}^K
               \frac{w_l}{l}\mathop{\mathrm{tr}}(Y^l)
                                  e^{2\pi\mathrm i lj/p}\right|
             &\gg b^{-1/3},
      \\ \sum_{l=1}^K \frac{|\mathop{\mathrm{tr}}(Y^l)|^2}{l}
             &\gg d b^{-1/3}.
 \end{aligned}}                                                       \tag{2}
~~~

Here $b$ is the actual normalized log volume in the [fixed-width threshold](the-exact-abel-threshold-at-a-fixed-number-of-positions-per-dimension.md#the-formula). Thus at width $N=Td$ any sequence with $b\to0$ requires this large signal in powers of a contraction at lags $o(d)$. The contraction can be formed just from the relation space. We give a second estimate for the shift autocorrelations of the [weighted Gaussian phases](optimizing-the-weighted-gaussian-on-the-prime-cycle.md#the-distribution-inside-the-ellipsoid) below.

## The endpoints and a rank one difference

Let $C$ denote multiplication by $\alpha$ in the power basis. It is unimodular. For $q\ge d$ write $G_q=\sum_{i<q}v_i v_i^{\mathsf T}$ and $D_q=\tfrac12\ln\det G_q$. We have $D_d=0$ and $D_N\le\ln Z$ by Cauchy–Binet. The inclusion of more columns increases the Gram matrix. Thus the increments $D_q-D_{q-1}$ for $q>d$ are nonnegative and nonincreasing. Indeed the matrix determinant lemma gives

~~~math
         e^{-2(D_q-D_{q-1})}=1-v_0^{\mathsf T}G_q^{-1}v_0
                            =1-v_{q-1}^{\mathsf T}G_q^{-1}v_{q-1}.
~~~

For the first equality use that deleting the first column leaves the translate by $C$ of the preceding word.

In a word of length $q=\lfloor N/2\rfloor$ the two endpoint squared lengths in this normalization are bounded by $2D_q/(q-d)\ll b$. Every position in the full word can be an endpoint of such a subword. Its Gram matrix is a conjugation of $G_q$ by the appropriate power of $C$ and its transpose, and is dominated by $G_N$. Consequently

~~~math
                         \max_{i\lt N}\|a_i\|_2^2\ll b .                 \tag{3}
~~~

Also $H\le \ln Z/(N-d)$. To see this, the columns of the coefficient shifts of the minimal polynomial fitting in length $N$ form an integer basis of the relation lattice by monic division. Their volume is $\sqrt{\det G_N}$. Indeed, writing the power columns as $[I_d,B]$, another relation basis has blocks $-B,I_{N-d}$ and the squared volume is $\det(I+B^{\mathsf T}B)$. Each successive orthogonal length of the shifts is at least $e^H$ by Jensen's formula and Parseval applied to a monic multiple of the minimal polynomial.

Put $B=G^{-1/2}C G^{1/2}$ from now on and $a=a_{N-1}$. The identities $B a_i=a_{i+1}$ for $i<N-1$ give

~~~math
          Y=B(I-aa^{\mathsf T}),\qquad
          B(I-aa^{\mathsf T})B^{\mathsf T}=I-a_0a_0^{\mathsf T}.
~~~

In particular $`\|B\|_{\rm op}\le(1-\|a\|_2^2)^{-1/2}`$, and $B-Y=(Ba)a^{\mathsf T}$ has nuclear norm $O(b)$. The contraction $Y$ has spectral radius strictly below one. An eigenvector with eigenvalue of modulus one would give equality of norms under the compression, hence lift to such an eigenvector of the nilpotent shift.

## Comparing logarithms on the circle

For $|z|=1$ the determinant lemma gives

~~~math
      R(z)=\frac{\det(I-zB)}{\det(I-zY)}
             =1-z a^{\mathsf T}(I-zY)^{-1}Ba .
~~~

Use normalized arclength. For a complex vector $u$ write $`h_u(z)=u^*(I-zY)^{-1}u`$. This is analytic on a neighborhood of the closed disk and has real part at least $`\|u\|_2^2/2`$ there on $|z|\le1$. Indeed

~~~math
    2\mathop{\mathrm{Re}}(I-zY)^{-1}-I
        =(I-zY)^{-*}(I-|z|^2Y^*Y)(I-zY)^{-1}\succeq0 .
~~~

The analytic square root with positive real part for $u\ne0$ satisfies $`|h_u|^{1/2}\le\sqrt2\,\mathop{\mathrm{Re}}\sqrt{h_u}`$. The mean value formula gives $`\int |h_u|^{1/2}\le\sqrt2\|u\|_2`$. Polarizing with the four vectors $a+\mathrm i^j Ba$ gives

~~~math
       \int\ln^+|R|\le 2\int|a^{\mathsf T}(I-zY)^{-1}Ba|^{1/2}
                                            \ll\sqrt b .
~~~

Here we used $\ln(1+x)\le2\sqrt x$ for $x\ge0$. The mean of $\ln|R|$ is $H\ge0$ by Jensen's formula, so its absolute mean is $O(\sqrt b)$ as well.

On the unit circle the Fourier expansion of $H-\ln|R|$ is

~~~math
       \mathop{\mathrm{Re}}\sum_{l\ge1}
                        (s_l-\mathop{\mathrm{tr}}Y^l)z^l/l .
~~~

This follows from each linear factor by reflection across the circle for roots outside the disk, with the usual integrable logarithmic singularities on the circle. One may first contract all folded roots radially and pass to the limit in $L^1$. The displayed function has $L^1$ norm $O(\sqrt b)$. Convolution with the Fejér kernel of degree $K$ followed by sampling on the $p$-cycle does not increase this bound. Indeed the kernel is nonnegative and every translate has sampled mean one since $p>K$. This proves (1).

## The cutoff for a given volume

To keep the quadratic information, for complex moments $c_l$ write

~~~math
      \mathcal C_c(k,K)=\max_{0\le y\le k+d,\ \widehat y_0=d}
            \sum_{l=1}^K
           \frac{w_l\mathop{\mathrm{Re}}(c_l\overline{\widehat y_l})
                              -w_l^2|\widehat y_l|^2/2}{l} ,
      \qquad
      \widehat y_l=\frac1p\sum_{j=0}^{p-1}y(j)e^{-2\pi\mathrm i lj/p}.
~~~

By (1), uniformly at $p>2K$ and $k=Ad$,

~~~math
     |\mathcal C_s(k,K)-\mathcal C_{\mathop{\mathrm{tr}}Y^\bullet}(k,K)|
                                    \ll_A d\sqrt b .                   \tag{4}
~~~

Indeed the difference for any common trial $y$ is bounded by $k+d$ times the absolute mean in (1).

We recall why the [subdegree argument (10)](../2026-12-18/a-tauberian-cutoff-for-the-angular-frequencies-of-the-gram-determinant.md#a-necessary-signal-below-the-degree) works with $b$ in place of $H$. Write $T_P(j)$ for the volume of the first $j$ coefficient shifts of the minimal polynomial $P$ and $E(j)=\ln T_P(j)-jH$. Put $q=\lfloor c_0 d b^{-4/3}\ln(1/b)\rfloor$ with $c_0$ a small fixed positive number. By the [fourth-root lower bound (2)](../2026-12-18/a-degree-uniform-fourth-root-bound-by-sorting-the-rotated-shifts.md),

~~~math
           d+\ln T_P(q)\gg c_0^{1/4}d b^{-1/3}\ln(1/b)
~~~

with an absolute implied constant for small enough $b$. Since $H\le 2b$, choosing $c_0$ small gives $E(q)\gg d b^{-1/3}\ln(1/b)$. The [Tauberian comparison (2)](../2026-12-18/a-tauberian-cutoff-for-the-angular-frequencies-of-the-gram-determinant.md#the-finite-test) gives

~~~math
            E(q)+d\ll\frac{\ln(q/d)}{\ln(k/d)}
                 \left(\mathcal C_s(k,K)+d+\frac{kd}{K+1}\right).
~~~

Choose $A$ sufficiently large, then $B_0$ large enough to absorb $kd/(K+1)$. Thus $\mathcal C_s(k,K)\gg d b^{-1/3}$ and (4) gives this lower bound with $\mathop{\mathrm{tr}}Y^l$ in place of $s_l$. Dropping the quadratic term gives the first part of (2), and completing the square gives the second. In particular no extra error proportional to the number of lags appears in this argument.

## The compression of a long shift

We now use Lewis coordinates. Write

~~~math
      T=\left(\sum_{i\lt N}a_i a_i^{\mathsf T}/\omega_i\right)^{-1/2},
      \qquad T a_i=\omega_i u_i,\qquad \|u_i\|_2=1,
      \qquad W=(\sqrt{\omega_i}u_i^{\mathsf T})_{i\lt N}.
~~~

Thus $W^{\mathsf T}W=I_d$ and $\sum_i\omega_i=d$. The weights are the unique fixed point of the map sending positive $q_i$ to

~~~math
           \left(a_j^{\mathsf T}
              \left(\sum_i a_i a_i^{\mathsf T}/q_i\right)^{-1}
                                                      a_j\right)^{1/2}
~~~

in coordinate $j$. By matrix order this map contracts the maximum distance of the logarithms by a factor $1/2$ and is monotone in every variable. The weights are unchanged by any invertible common linear transformation of the columns. If $\eta=\max_i\omega_i$, then $T^2\preceq\eta I$ and hence $`\eta\le\max_i\|a_i\|_2^2\ll b`$ by (3).

For all integers $l\ge1$ we claim

~~~math
       \boxed{\displaystyle
         \left|\mathop{\mathrm{tr}}(W^{\mathsf T} S^l W)-s_l\right|
                                    \ll l\eta .}                       \tag{5}
~~~

In particular the normalized error tends to zero uniformly up to any lag $o(d/\eta)$. This is a pointwise estimate. The summed result (1) used powers of the ordinary compression $Y$.

Deleting an endpoint leaves a spanning list. Its Lewis weights on the remaining positions cannot decrease, since deleting a term in the matrix sum increases the update map at the old weights, and iteration converges. The lists after the two possible deletions are related by an invertible map. Their common weights in order therefore majorize both $\omega_i$ and $\omega_{i+1}$ for $0\le i<N-1$. As their sum is $d$,

~~~math
        \sum_{i=0}^{N-2}|\omega_{i+1}-\omega_i|
                  \le\omega_0+\omega_{N-1}\le2\eta.                   \tag{6}
~~~

Let $B_1=TBT^{-1}$. In particular $B_1 u_i=(\omega_{i+1}/\omega_i)u_{i+1}$ up to the last position. If $`\sigma=\|B_1\|_{\rm op}`$, the frame identity gives

~~~math
     B_1 B_1^{\mathsf T}
         =\sum_{i\lt N-1}\frac{\omega_{i+1}^2}{\omega_i}
                          u_{i+1}u_{i+1}^{\mathsf T}
                     +\omega_{N-1}(B_1u_{N-1})(B_1u_{N-1})^{\mathsf T}
         \preceq (\sigma+\eta\sigma^2)I_d .
~~~

Thus $\sigma\le(1-\eta)^{-1}$. Subtract the frame identity and use (6). With $`\|\cdot\|_*`$ denoting the nuclear norm, the sum of the singular values, we obtain

~~~math
       \|B_1 B_1^{\mathsf T}-I_d\|_*
          \le \sigma\sum_{i\lt N-1}|\omega_{i+1}-\omega_i|
                       +\omega_0+\sigma^2\omega_{N-1}\ll\eta .        \tag{7}
~~~

## Folding the singular values

The following comparison works for every invertible matrix $B_1$. In its polar decomposition $B_1=U V$, with $U$ positive definite and $V$ unitary, put

~~~math
      U'=\min(U,U^{-1}),\qquad C_1=U' V,\qquad
      J=\sum_j\ln^+\sigma_j(B_1).
~~~

The minimum acts on eigenvalues. For $|z|=1$ we have

~~~math
               |\det(I-zB_1)|\le e^J|\det(I-z C_1)|.                  \tag{8}
~~~

To prove it suppose $I-zV$ invertible and set

~~~math
      \mathrm i H_0=(I+zV)(I-zV)^{-1},\qquad
      D_0=(I-U)(I+U)^{-1}.
~~~

Both $H_0$ and $D_0$ are Hermitian. Direct multiplication gives

~~~math
       (I-zB_1)(I-zV)^{-1}
                         =\tfrac12(I+U)(I+\mathrm i D_0 H_0).
~~~

Let $D_0=J_0|D_0|$ with $J_0$ a Hermitian involution, assigning sign one at zero. Put $X=|D_0|^{1/2}H_0|D_0|^{1/2}$. By cyclic permutation in the determinant and Hadamard's inequality,

~~~math
    |\det(I+\mathrm i D_0H_0)|
       =|\det(I+\mathrm i J_0 X)|
       \le |\det(I+\mathrm i X)|=|\det(I+\mathrm i |D_0|H_0)|.
~~~

Indeed in an orthonormal eigenbasis of $X$ the squared column lengths of $I+\mathrm i J_0 X$ are $1+\lambda_j(X)^2$ because the diagonal of $J_0$ is real. Replacing $D_0$ by $|D_0|$ corresponds to replacing $U$ by $U'$. The ratio of the two prefactor determinants is $\det(I+U)/\det(I+U')=e^J$. Continuity proves (8) everywhere on the circle.

For the present $B_1$ the log gap in (8) is nonnegative with mean $J-H$, since $C_1$ is a contraction. Taking a Fourier coefficient, with the same reflection as in (1), gives

~~~math
                |\mathop{\mathrm{tr}}C_1^l-s_l|
                                     \le 2l(J-H).                       \tag{9}
~~~

Also $`J+\|B_1-C_1\|_*\ll\eta`$ by (7), since for $s>1$ both $\ln s$ and $s-1/s$ are at most $s^2-1$.

## Accumulating only the variation of the weights

For $l\ge0$ put

~~~math
       F_l=\sum_{i+l\lt N}m_{i,l}u_{i+l}u_i^{\mathsf T},
          \qquad m_{i,l}=\min_{i\le j\le i+l}\omega_j .
~~~

Then $F_0=I_d$ and every $F_l$ is a contraction by Cauchy–Schwarz and the two endpoint frame bounds, since $m_{i,l}\le\min(\omega_i,\omega_{i+l})$. The coefficient in $W^{\mathsf T}S^l W$ is $\sqrt{\omega_i\omega_{i+l}}$. Its difference from $m_{i,l}$ is at most the total variation inside the interval $[i,i+l]$. Thus

~~~math
              \|F_l-W^{\mathsf T}S^l W\|_*\le 2l\eta .
~~~

We also have $`\|B_1 F_l-F_{l+1}\|_*\ll\eta`$. Indeed for $j=i+l<N-1$ the change in coefficient is at most

~~~math
        \left|m_{i,l}\frac{\omega_{j+1}}{\omega_j}
                       -\min(m_{i,l},\omega_{j+1})\right|
                                           \le|\omega_{j+1}-\omega_j|.
~~~

This follows by separating the cases $\omega_{j+1}\ge m_{i,l}$ and $\omega_{j+1}<m_{i,l}$, using $m_{i,l}\le\omega_j$. The single terminal term costs at most $\sigma\eta$. Apply (6). Replacing $B_1$ by $C_1$ costs at most another $O(\eta)$ in nuclear norm since $F_l$ is a contraction. Telescoping with the contraction $C_1$ gives $`\|F_l-C_1^l\|_*\ll l\eta`$. Taking traces and using (9) proves (5).

## Autocorrelations on the prime cycle

In the setting of the [weighted frequency count (2)](optimizing-the-weighted-gaussian-on-the-prime-cycle.md#counts-and-optimal-weights), suppose the minimizing span is generated by all fitting coefficient shifts of the minimal polynomial of a nontorsion unit $\alpha$. Here take $N$ equal to the length of the power list in that result. The column space of $W_0$ above is exactly the orthogonal complement used there. The Lewis weights therefore agree, and the orthonormal frame $W$ agrees up to an orthogonal change of its column coordinates.

The bound $\eta=o(1)$ follows from the [small projection estimate (5)–(6)](long-gaps-from-lifts-in-lewis-coordinates.md#small-coordinate-projections). The proof of (5) uses only $\eta$ sufficiently small after the construction of the frame. Let $r$ be uniform on $S_\omega(c)$ from the weighted frequency count, $c>0$ fixed. Put $y_i=m\theta_i(r)/\sqrt{\omega_i}$ for the signed centered phases $\theta_i(r)$. For any lag $l\ge1$ and fixed $\epsilon>0$,

~~~math
      \Pr\left\{\left|\frac1d\sum_{i+l\lt N}y_i y_{i+l}
                             -\frac c d s_l\right|
                  >\epsilon+C c l\eta/d\right\}
                      \le e^{-c_{\epsilon,c} d}                        \tag{10}
~~~

for an absolute $C$ and some $c_{\epsilon,c}>0$ at sufficiently large inputs.

Here are details for the quadratic test. Under the uniform law $`\|y\|_2^2\le cd`$. The [Gaussian comparison (11)–(12)](optimizing-the-weighted-gaussian-on-the-prime-cycle.md#adding-a-small-gaussian-in-the-projected-space) gives the following properties. The vector $y$ splits as $Wz+y_\perp$ and, outside a set of probability $\exp(-\Omega_\delta(d))$, one has $`\|y_\perp\|_2\le\delta\sqrt d`$ for any fixed $\delta>0$. Adding independent centered Gaussian noise of covariance $\delta^2 I_d$ to $z$ gives a vector $z'$ with density at most $\exp(o_\delta(d))$ times the centered Gaussian density of covariance $(c+\delta^2)I_d$. Both estimates transfer from the lattice Gaussian by the pointwise domination proved there.

For a centered Gaussian $g$ of covariance $v I_d$ and a real contraction $Q$ the variable $g^{\mathsf T}Q g/d$ differs from $v\mathop{\mathrm{tr}}Q/d$ by more than any fixed positive tolerance with probability $\exp(-\Omega(d))$ at fixed $v>0$. Indeed diagonalize the symmetric part. Each resulting centered term before division by $d$ has moment generating function $e^{-t v\lambda}(1-2tv\lambda)^{-1/2}$ for $|\lambda|\le1$, with log $O(t^2 v^2)$ at $|t|v\le1/4$. Multiply and use exponential Markov bounds in both directions.

Apply this with $Q=W^{\mathsf T}S^l W$ to $z'$ by the density comparison. The same Gaussian estimate bounds the norm of the added noise by $2\delta\sqrt d$ except with exponentially small probability. Hence $`\|Wz'-y\|_2\le3\delta\sqrt d`$ on the good event. The normalized quadratic forms for the shift differ by at most $3\delta(2\sqrt c+3\delta)$ there, and the covariance correction costs at most $\delta^2$. Choose $\delta$ sufficiently small for the given tolerance and use (5). This proves (10) and permits simultaneous testing of $\exp(o(d))$ prescribed lags by the union bound.

The large signal (2) and the phase law (10) concern different orders of shifting and projecting. A uniform upper bound on the first absolute mean in (2) along all small-volume inputs would exclude $b\to0$ and prove the desired linear bound on the threshold. The estimates here give no such upper bound.
