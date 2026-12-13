# Reading all expanding conjugates from negative trace eigenvalues

Let $y$ be a nontorsion algebraic unit with reciprocal minimal polynomial $P$ of degree $d$. List the positive logarithms of the conjugate moduli as $h_1\ge\cdots\ge h_r>0$, counting both members of each complex conjugate pair. Put $H=\sum_i h_i=\ln M(y)$. At each integer width $k\ge d$ form the real symmetric matrix
```math
             T_k=\big(\mathop{\rm Tr}_{\mathbb Q(y)/\mathbb Q}
                          (y^{j-\ell})\big)_{0\le j,\ell\lt k}.
```
It has exactly $r$ negative eigenvalues. Write their absolute values in decreasing order as $m_1,\ldots,m_r$. For $s>0$ put
```math
    F_k(s)=\frac{\sinh(ks)}{\sinh s}-k,\qquad
    b_i=F_k^{-1}\big(m_i/(r-i+1)\big).
```
The inverse here is single-valued from $(0,\infty)$ to $(0,\infty)$ since $k\ge2$. For **all reciprocal signatures**, all these positive estimates are lower bounds on the corresponding logarithms, and
```math
 0\lt b_i\le h_i,\qquad
 0\le H-\sum_i b_i\le\frac{16d(\ln(2d)+H)}{k-1}.                      \tag{1}
```
Thus the cumulative number of expanding conjugates beyond radius $e^s$ is bounded below by $`\#\{i:b_i>s\}`$ at every $s\ge0$. Integrating the difference of the two counts in $ds$ gives exactly the loss in (1). One can replace $b_i$ by $\max_{j\ge i} b_j$ for lower estimates in decreasing order. A simpler two-sided estimator is
```math
        \sum_{i=1}^r\big|\ln m_i-(k-1)h_i\big|
                \le 8d(\ln(2d)+H).                                       \tag{2}
```
Clipping $\ln m_i$ at zero preserves (2). In particular the error numerators in (1) and (2) are independent of the width, including when the degree and signature vary.

## Signed Vandermonde decomposition

List the conjugates as $\alpha_i$. In this section an index ranges over all $d$ roots unless specified otherwise. Write $`i^*`$ for the index of $1/\overline{\alpha_i}$, and let $J$ be this permutation on the rows. It fixes precisely the roots on the unit circle. Define
```math
 V_{ij}=\frac{\alpha_i^j}{\max(1,|\alpha_i|^{k-1})},\qquad
 D_{ii}=\exp\big((k-1)|\ln|\alpha_i||\big).
```
Then $`T_k=V^*DJV`$. Indeed the term in position $(j,\ell)$ from row $i$ is $`\overline{\alpha_i}^{\,j-\ell}`$, as the two normalizing row factors multiply to $D_{ii}$. Conjugation permutes the roots. The diagonal $D$ commutes with $J$. Each expanding root gives one exchanged pair of rows, with eigenvalues $\pm e^{(k-1)h_i}$ for $DJ$. Every unit-circle row gives one positive eigenvalue. The first $d$ columns of $V$ are an invertible normalized Vandermonde matrix. Surjectivity and the inertia of a Hermitian form give the asserted number of negative eigenvalues of $T_k$.

Here is a shorter width-dependent estimate for comparison:
```math
 0\le H-\frac1{k-1}\sum_{i=1}^r\ln^+\!\left(\frac{m_i}{kd}\right)
       \le\frac{2(d-1)H+d\ln(kd)}{k-1}.                                 \tag{3}
```
Set $`B=VV^*`$, so $`\|B\|\le kd`$ from the entry bounds. The nonzero eigenvalues of $T_k$ equal those of $B^{1/2}DJ B^{1/2}$. Dropping its positive part before the congruence and using the singular-value min–max bound gives $`m_i\le kd\,e^{(k-1)h_i}`$ for each $i$.

Let $E$ consist of the orthonormal negative eigenvectors of $DJ$, as a matrix with $r$ columns. On $B^{-1/2}E$ the negative form has reference eigenvalues $e^{(k-1)h_i}$ with metric $`E^*B^{-1}E`$. The product bound from the Ritz principle therefore gives
```math
          \prod_{i=1}^r m_i\ge\frac{e^{(k-1)H}}{\det(E^*B^{-1}E)}
                   \ge e^{(k-1)H}\frac{\det B}{(kd)^{d-r}}.              \tag{4}
```
The second bound is Jacobi's complementary minor identity in an orthonormal basis starting with $E$, followed by $`\|B\|\le kd`$. For the determinant, write $A_k$ for the integral matrix whose columns are $1,y,\ldots,y^{k-1}$ in the power basis and $W_k^2=\det(A_k A_k^{\mathsf T})$. Factoring the unnormalized evaluation matrix through the degree-$`d`$ Vandermonde gives
```math
       \det B=|\mathop{\rm disc}P|\, W_k^2 e^{-2(k-1)H}
                   \ge e^{-2(d-1)H}.
```
Indeed $W_d=1$ and $W_j/W_{j-1}\ge M(y)$ at $j>d$ by the finite Gram bound. Take logs in (4) and use $\ln^+(z)\ge\ln z$ to get (3). [Finite Gram inequality, equation (4)](how-often-one-multiplicative-step-leaves-a-low-energy-spectral-set.md#the-exact-finite-dimensional-distortion)

## A finite bound down to the smallest expanding modulus

For a reciprocal row pair, with $|\alpha_i|=e^h>1$, both rows of $V$ have squared norm $\sum_{j<k}e^{-2jh}$. Their inner product is $k e^{-(k-1)h}$ because the two roots have the same angle. The negative rank-one term in $T_k$ has trace in absolute value
```math
             e^{(k-1)h}\frac{\|V_{i,\cdot}-V_{i^*,\cdot}\|^2}{2}
                       =F_k(h).
```
The remaining terms in $-T_k$ are negative semidefinite, so the sum of the $r$ positive rank-one terms dominates $-T_k$. Removing the $i-1$ terms associated with the largest $h_j$ shifts the eigenvalue indices by at most $i-1$. Interlacing and the trace of the remaining positive semidefinite sum give
```math
                  \sum_{j=i}^r m_j\le\sum_{j=i}^r F_k(h_j).               \tag{5}
```
In particular $m_i\le(r-i+1)F_k(h_i)$, and $m_r\le F_k(h_r)$ has no dimension factor. The identity $F_k(h)+k=\sum_{j<k}e^{(k-1-2j)h}$ proves strict monotonicity by pairing opposite exponents. At $kh\to0$, $F_k(h)\sim k(k^2-1)h^2/6$. For a reciprocal quadratic the positive and negative row combinations are orthogonal and there are no other rows, so $m_1=F_k(h_1)$ exactly.

## Extrapolating the inverse over the two ends of the word

Write $V_d$ for the normalized matrix at width $d$ itself and put
```math
       A=V_d^{-1},\qquad
       \Delta=|\det V_d|=\sqrt{|\mathop{\rm disc}P|}\,e^{-(d-1)H}.
```
There is a right inverse $C$ of the width-$`k`$ matrix $V$ made from two copies of $A$. For a target supported on the roots with $|\alpha_i|\le1$, interpolate using $A$ and place the coefficients at the first $d$ sites. The values at all remaining roots vanish and changes to their row normalization have no effect. For a target supported on the expanding roots, interpolate using $A$ and place the coefficients at the last $d$ sites. On this support the shifting and the change of normalization multiply each value by $(\alpha_i/|\alpha_i|)^{k-d}$. Precompose by its inverse phase. This gives $VC=I_d$ for every $k\ge d$, also when the two sets of sites overlap.

In the orthogonal decomposition into the two sets of target roots, the inequality $`\|v+w\|^2\le2(\|v\|^2+\|w\|^2)`$ bounds $`C^*C`$ from above by twice a block diagonal matrix. Its blocks are principal compressions of $`A^*A`$, with the second conjugated by the diagonal unitary phase. For each $j$, the product of the largest $j$ eigenvalues of a block is at most $d^{2(d-j)}/\Delta^2$. This follows by interlacing and reciprocal singular values, since the product of all singular values of $V_d$ is $\Delta$ and $`\|V_d\|\le d`$. The inequality also holds for an empty product. Distribute the largest $r$ eigenvalues of the block diagonal matrix across its two blocks to get
```math
                 \det(E^*C^*CE)\le 2^r d^{4d-2r}/\Delta^4.
```
On $CE$ the form $-T_k$ is again the positive reference diagonal with metric $`E^*C^*CE`$, since $VC=I_d$. The Ritz bound now gives
```math
        (k-1)H-\sum_i\ln m_i
              \le J_0=r\ln2+(4d-2r)\ln d-4\ln\Delta.                   \tag{6}
```
In particular the product lower bound in (6) no longer contains $k$ in the error.

## Paying for all close pairs once

Apply the unitary sum and difference transformation to the paired rows of $V_d$. Each transformed row has norm at most $\sqrt{2d}$. A difference row of a pair with expanding log modulus $h_i$ has the stronger bound $\sqrt{2d}\min(1,d h_i)$. At each position the common phase cancels from the absolute difference, and on the positive real axis the derivative of $e^{-t}$ has absolute value at most one. Hadamard's inequality gives
```math
            \Delta\le (2d)^{d/2}\prod_i\min(1,d h_i).
```
Since $\Delta\ge e^{-(d-1)H}$, it follows that
```math
 U_0:=r\ln r+\sum_{i=1}^r\ln(1+1/h_i)
      \le \tfrac32d\ln(2d)+(d-1)H.                                      \tag{7}
```
Indeed $1+1/h\le 2d\max(1,1/(dh))$ and $r\le d/2$.

Put $z_i=\ln m_i-(k-1)h_i$ and write $z_+=\max(0,z)$, $z_-=\max(0,-z)$. Bound (5) and the geometric sum give
```math
 m_i\le r F_k(h_i)
       \le r e^{(k-1)h_i}/(1-e^{-2h_i})
       \le r e^{(k-1)h_i}(1+1/(2h_i)).
```
Thus $\sum_i(z_i)_+\le U_0$. By (6), $\sum_i(z_i)_-\le U_0+J_0$. Using $J_0\le(9/2)d\ln(2d)+4(d-1)H$ proves (2).

Finally, if $b_i\ge h_i/2$, the same geometric sum at $b_i$ gives
```math
   (k-1)(h_i-b_i)\le (z_i)_-+\ln r+\ln(1+1/h_i).
```
If $b_i<h_i/2$, bound $m_i\le rF_k(h_i/2)$ to obtain the same right side as an upper bound on $(k-1)h_i/2$. In both cases the loss is at most twice the displayed right side. Summing gives $(k-1)\sum_i(h_i-b_i)\le2(2U_0+J_0)$, which implies (1). The integral identity follows by writing each nonnegative number as the integral of its threshold indicators.

## What can be read at a prime

At a prime $p$ let $n=\lfloor\log_2p\rfloor$, $b=e^{-\sqrt n}$ and $E(h)=\sum_{j<n}\sin^2(\pi h x^j/p)$. The single-annulus recovery theorem applies at all sufficiently large primes with $\mathop{\rm ord}_p(x)>p^{1/3}$ and $`|\{h:b/2<E(h)\le b\}|\ge p^{9/16}`$. It recovers the degree and the first $d$ integral power traces of the marked algebraic unit from the finite data, hence recovers $P$ by Newton's identities. If this recovered polynomial is reciprocal, its positive and negative power traces agree, and its recurrence gives every entry of $T_k$ for any requested $k\ge d$. Therefore (1)–(5) apply to the marked source at that same prime. For large $k$ the entries here are obtained by the recovered recurrence. The evidence at the prime only needs to recover $P$ once. [Single-annulus reconstruction, equation (1)](recovering-the-polynomial-of-ordinary-subset-sums-from-one-energy-annulus.md)

In particular choose $k=n$, so the matrix uses only lags of the original word. The inverse gives $d<0.62\sqrt n$ and $H\le (7/16)\ln2+o(1)$, hence the loss in (1) is $O(\ln n/\sqrt n)$. A nontorsion unit satisfies $H\gg[\ln(2d)]^{-3}$ by the explicit Dobrowolski bound and bounded-degree finiteness. Consequently the relative loss is $O((\ln n)^4/\sqrt n)$ uniformly on these eligible reciprocal reductions. For individual annuli, if $a\ge0$ and $\eta>0$, the number of indices with $h_i>a+\eta$ and $b_i\le a$ is at most $16d(\ln(2d)+H)/((k-1)\eta)$. [Degree and measure from the one-annulus inverse](how-often-one-multiplicative-step-leaves-a-low-energy-spectral-set.md#the-sharp-constant-using-only-one-nonzero-annulus) · [Voutier's explicit height bound](https://arxiv.org/abs/1211.3110)

The estimate measures the total positive log radius $H$ even when it is distributed among many small expanding exponents. A uniform positive lower bound for this total over all nontorsion reciprocal units remains open.
