# Full volume for ordinary sums with exact cardinality and position moments

Let $\alpha$ be a fixed nontorsion algebraic unit, $H=\ln M(\alpha)$, and let $d,s$ count the conjugates of modulus greater than one and equal to one, respectively. Count both members of every complex pair. Assume
~~~math
                    H\le H_c,\qquad H\ln d\le c<1/4 ,
~~~
with $0<c<1/4$ fixed and $H_c$ sufficiently small as in the [signed rounding theorem](signed-digit-rounding-for-cyclic-contractions-in-logarithmic-dimension.md). The hypothesis has no dependence on $s$.

**Theorem.** For every sufficiently large $n$ the number of distinct subset sums of $1,\alpha,\ldots,\alpha^{n-1}$ is
~~~math
                          \asymp_{\alpha,c,r} n^s e^{nH}.                \tag{1}
~~~
At **every** prime $p$ and every reduction $x$ of $\alpha$ the corresponding number at $x$ is
~~~math
                          \asymp_{\alpha,c,r}\min(p,n^s e^{nH}).         \tag{2}
~~~
Both conclusions persist under either of the following restrictions.

* Take exactly $k$ positions for any $|2k/n-1|\le\rho_c$ with some fixed $\rho_c>0$.
* For any fixed nonnegative integer $r$, prescribe half the integer position moments through order $r$. Precisely, put $N=2^{r+1}\lfloor n/2^{r+1}\rfloor$ and require $\sum_{i\in I}i^j=\tfrac12\sum_{i<N}i^j$ for $0\le j\le r$, using $i^0=1$.

The constants and the starting width can depend on the unit. The estimates give full logarithmic growth with the same polynomial factor as for unrestricted digits, even for one exact cardinality. Earlier [expanding and neutral volume estimates](../2026-12-12/binary-volume-with-several-expanding-and-neutral-conjugates.md) used interior on an arithmetic progression of positions. Here the expanding coordinate can use every position.

## Stable and oscillating coordinates of a real input

Use $T$ and $b$ from the signed rounding theorem, so $T$ acts by inverse expanding conjugates on their real embedding space. Include one frequency $\lambda$ for each inverse neutral conjugate, and include $\lambda=1$. Close the set under complex conjugation, recording values at conjugate frequencies as conjugate coordinates. At $\lambda=1$ use powers $0\le j\le r$, and at the other frequencies use just $j=0$. All frequencies have modulus one. Define on a real block of length $B$
~~~math
  S_B(z)_{\lambda,j}
      =\sum_{i=0}^{B-1}\left(\frac{i-B}{B}\right)^j\lambda^{i-B}z_i .
~~~
The target is a fixed finite-dimensional real space with conjugate coordinates identified as above. We use the maximum of the coordinate moduli as its norm. For every sufficiently large $B$ and every target $y$, there is a real block satisfying
~~~math
    S_B(z)=y,\qquad \sum_{i\lt B}T^ib z_i=0,\qquad
                  \|z\|_\infty\le C_{\alpha,r}|y|/B.                   \tag{3}
~~~
For a proof take $P$ to be the real characteristic polynomial of $T$ of degree $d$ and use $z$ equal to the coefficients of $P$ times a polynomial of length $B-d$. This gives the stable equality by Cayley–Hamilton. In the remaining linear map, each row at frequency $\lambda$ and power $j$ has entries
~~~math
        P(\lambda)\lambda^{i-B}((i-B)/B)^j+O_{\alpha,r}(1/B)
                     \qquad(0\le i\lt B-d).
~~~
This follows by expanding the shift by each exponent of $P$. Its Hermitian row Gram matrix divided by $B$ converges to a positive definite matrix. Different frequencies are asymptotically orthogonal by summation by parts against a bounded geometric sum. At one frequency the limit is $|P(\lambda)|^2$ times the Gram matrix of the indicated monomials on $[-1,0]$. No $P(\lambda)$ vanishes. Multiplying the adjoint by the inverse Gram matrix gives a right inverse with each output coordinate $O_{\alpha,r}(|y|/B)$ since the number of rows is fixed and entries are bounded. Conjugation symmetry gives real coefficients, or one can average the solution with its conjugate. Multiplying by $P$ costs a fixed factor. This proves (3).

## Tracking the oscillating coordinates during rounding

We use the unmodified Blaschke product $A(z)=\sum a_j z^j$ in the [rounding proof](signed-digit-rounding-for-cyclic-contractions-in-logarithmic-dimension.md#applying-a-finite-blaschke-product). Fix a small $\eta>0$ depending only on $c$ so that inputs bounded by $2\eta$ fit the strict margin in its equation (4). For every prescribed real reference sequence $v_i$ with $|v_i|\le\eta$, we claim that signs $s_i$ may be chosen with
~~~math
 \begin{aligned}
   &\sum_{i\ge0} T^i b(s_i-v_i)=0,
   \\ &\left|\sum_{i\lt L}(i-L)^j\lambda^{i-L}(s_i-v_i)\right|
                     \le C_{\alpha,c,r}\quad\text{for every }L,\lambda,j .
 \end{aligned}                                                         \tag{4}
~~~
The polynomial weights here are based at the **end** of the prefix. This will allow exact integer correction on a fixed number of further sites.

Choose a large aligned block length $B=2^a m$ in the dyadic construction, with $m$ the base length from that proof. At the beginning of each such block we will add a correction $z$ to the reference on the whole block. This choice uses only the preceding history and the given reference. Require $`\|z\|_\infty\le\eta`$ and the stable equality in (3). Run the causal clipping and rounding rules with this adjusted input. We specify the correction below.

At this one level of the construction impose an additional test on every block of length $B$. In local coordinates its error vector is $u_0,\ldots,u_{B-1}$. Require the norm of
~~~math
        S_B\left(\left(\sum_{k=0}^i a_{i-k}u_k\right)_{0\le i\lt B}\right)
~~~
to be at most $B^{2/3}/2$. This test is applied together with the distant-row test at this level, before restoring means. Each real linear form in the test has coefficient two-norm $O_{\alpha,r}(\sqrt B)$ by the triangle inequality for shifts and $\sum |a_j|<\infty$. Conditional on any good incoming history the laws before this deletion have exponential-moment constant at most two. Thus the additional discarded probability is $O_{\alpha,r}(\exp(-c_{\alpha,r}B^{1/3}))$. By choosing $a$ large it fits the strict slack in the summable error budget of the [causal rounding lemma](signed-digit-rounding-for-cyclic-contractions-in-logarithmic-dimension.md#rounding-with-a-causal-sequence). There is only one additional deletion level, independent of the total length. The raw two-block argument for good histories still applies since the adjusted input is predictable and bounded on every path.

For the correction rule, let $L$ be the starting index of a block. Measure the preceding error by
~~~math
        e(L)_{\lambda,j}=
               \sum_{i\lt L}((i-L)/B)^j\lambda^{i-L}(s_i-v_i).
~~~
The contribution of these same errors to $e(L+B)$ is $C_B e(L)$, where the binomial theorem gives $`\|C_B\|=O_r(1)`$ uniformly in $B$. When $|e(L)|\le B^{2/3}$ take the solution of (3) with target $-C_B e(L)$. Its magnitude per site is $O_{\alpha,r}(B^{-1/3})\le\eta$ for large $B$. On all other histories take the zero correction. This defines the input before generating the block, also on histories which will later be discarded.

On a retained path from the empty history, clipping is inactive, so the error relative to the reference is the correction plus the convolution of $a$ with $u$. The portion of that convolution from sites before the block contributes at most $O_r(\sum_{j\ge1}j|a_j|)$ to the new block's $S_B$ since $|u_i|\le2$. This bound is finite because $A$ is holomorphic on a disk of radius greater than one. For large $B$ it is below $B^{2/3}/2$. Together with the added test, induction from zero gives $|e(L)|\le B^{2/3}$ at every block boundary. Between boundaries there are at most $B$ new terms, and the binomial coordinate change is uniformly bounded. Removing the powers of $B$ costs a fixed constant. The stable errors from each correction block vanish, and $A(T)=0$ kills the convolution. Passing to an infinite path as before proves (4).

## Counting distinct prefixes

For a large width $l$ allow real inputs of magnitude at most $\eta$, supported on $0,\ldots,l-1$. In the prescribed moment case require the input to have moments zero through $r$. In the cardinality case take only $r=0$ and require its sum to be $lw$, where $w=2k/n-1$ and $|w|\le\eta/4$. In either case the following pairs fill a set of volume $\gg_{\alpha,c,r} l^s$ in real dimension $d+s$.
~~~math
         \left(\sum_{i\lt l} T^i b v_i,
                  \ \left(\sum_{i\lt l}\lambda^{i-l}v_i\right)_{\lambda\ne1}\right).
~~~
Indeed start with the constant input $w$ in the cardinality case and zero in the moment case. Vary the first $d$ entries by small independent amounts. The stable component ranges over a translate of a fixed box by cyclicity. Keeping it fixed, (3) at $B=l$ restores the prescribed moments and fills a ball of radius $c_{\alpha,c,r}l$ in the other coordinates. The first $d$ perturbations cost $O_{\alpha,r}(1)$ in the normalized moments, and the radius constant can be chosen small enough for the total input bound.

Apply (4). Each distinct sign prefix value at $\alpha^{-1}$ determines its stable and oscillating evaluations. The possible stable errors lie in $T^l Z$ by the infinite equality and the zero reference tail. The other errors are bounded by a fixed constant by (4). Thus one prefix value covers volume at most $O_{\alpha,c,r}(e^{-lH})$. This gives $\gg_{\alpha,c,r}l^s e^{lH}$ different prefix values, all with the indicated bounded discrepancies. Real boxes here may be replaced throughout by fixed parallelepipeds, with Lebesgue volume in real and imaginary coordinates for each nonreal pair.

## Making the constraints exact

For cardinality, take $l=n-K$ with a fixed sufficiently large $K$. By (4) the sign sum differs from $lw$ by a bounded amount. Thus the sign sum required of the remaining $K$ sites differs from $Kw$ by that same bounded amount. Since $|w|\le\eta/4<1$ it lies in $[-K,K]$ for $K$ large, and it has the required parity. There are only boundedly many possible discrepancies. Retain the most frequent among representatives of the different prefix values and append the same completion to each. This preserves distinctness.

For the moment case take $l=N-K$ with $K$ a sufficiently large fixed multiple of $2^{r+1}$. Put $\epsilon_i=(1+s_i)/2$. The discrepancies
~~~math
           \sum_{i\lt l}(\epsilon_i-1/2)\binom{i-l}{j}
                          \qquad(0\le j\le r)
~~~
are bounded by (4), and integral. A block of length divisible by $2^{r+1}$ has even totals for these integer-valued polynomials, since the Thue–Morse split on each consecutive $2^{r+1}$ sites gives equal moments through $r$. This split follows from the vanishing order of $\prod_{a=0}^r(1-z^{2^a})$ at one.

Here is a direct justification that $K$ can absorb all these vectors. At offsets $i-l=0,\ldots,K-1$ start from a centered selection. A switch correcting order $j$ uses a translated set of all subset sums of $r+1$ steps with distinct subset sums. Start such a set with the even parity class of the steps, giving half of every moment. Fix the last $r+1-j$ choices and switch parity on the first $j$ steps. In the basis $\binom{i-l}{h}$ this changes no lower order and changes order $j$ by the product of the first $j$ steps, with either sign available by choosing the fixed parity. This follows from the $`j`$th finite difference, including the empty product at $j=0$.

To ensure the unused sites also have a centered selection, give each switch its own interval. Take an interval of length $2^{r+1}D_0$ with $D_0$ sufficiently large that the translated set lies in its first $D_0$ sites. Repeat the set in all $2^{r+1}$ consecutive blocks of length $D_0$ using centered selections. For each unused offset use the Thue–Morse split over the block numbers. Make the switch only on the first copy. This gives a centered starting configuration with the indicated change.

The two step lists $2^j$ and $3^j$, each indexed from $j=0$ to $r$, give coprime products at each order. Correct each of the finitely many possible discrepancy vectors in ascending order, allocating fresh intervals for the finitely many signed products required by Bézout at each stage. Later switches do not disturb earlier corrections, whatever the translations of their intervals. The maximal total length over this finite collection suffices, with further unused multiples of $2^{r+1}$ filled by the usual split. The discrepancy bound in (4) was independent of $l,K$, so this choice of $K$ is valid before selecting the prefix.

Retain the most frequent discrepancy vector and use its common correction. The translated binomial polynomials span all polynomials through degree $r$, so the moments are exact. Reverse the $N$ positions, preserving the half-moment conditions, to change inverse powers to positive powers up to a common scalar. Set any remaining sites to zero. The same reversal on all $n$ positions works for cardinality. Since $n-l$ is bounded, these lower counts give the lower half of (1).

## Every reduction

At an expanding conjugate $\zeta$, each positive-power binary endpoint has modulus $O_\alpha(|\zeta|^n)$. At contracting conjugates it is $O_\alpha(1)$, and at neutral ones it is at most $n$. The product of these radii, counting complex pairs twice, is $V\asymp_\alpha n^s e^{nH}$. Scale the real embedding space diagonally, respecting complex pairs, so all radii become $V^{1/\deg\alpha}$. This scaling has determinant one and preserves the product of moduli. Distinct native endpoints are at distance at least one in the maximum norm of the real and complex coordinates by their integral norm. This gives the upper half of (1) by volume packing.

For endpoints with the same reduction, the norm of every nonzero difference is divisible by $p$, so their scaled separation is at least $p^{1/\deg\alpha}$. The number in any one residue class is at most
~~~math
            \big(1+2(V/p)^{1/\deg\alpha}\big)^{\deg\alpha}
                        \ll_\alpha 1+V/p .
~~~
Dividing (1) by this bound gives (2), and its upper bound is immediate. This counts distinct endpoints even if the order at the prime is small. It neither assumes nor proves a uniform positive lower bound on $H$.

## The generating function and the finite-field cutoff

Let $V_n$ and $V_{n,p}$ be the native and reduced counts in any of the versions above, with the same constraints at a given width. Form $F(z)=\sum_{n\ge1}V_n z^n$ and $F_p(z)=\sum_{n\ge1}V_{n,p}z^n$. Put $L=L_p$ equal to the positive real solution of $L^s e^{HL}=p$ for large $p$. Then
~~~math
      L=\frac{\ln p-s\ln\ln p}{H}+O_{\alpha,c,r}(1).
~~~
The first index at which two distinct native values coalesce after reduction is $L+O_{\alpha,c,r}(1)$. Indeed at width $n$ every nonzero difference has absolute norm at most $C_\alpha n^s e^{nH}$ by the same embedding radii. It cannot vanish after reduction if this is less than $p$. On the other side, (1) exceeds $p$ once $n>L+C'_{\alpha,c,r}$. This determines the first coalescence to bounded additive error even for a prescribed layer.

Uniformly on $|z|\le e^{-H}$ we obtain
~~~math
             F_p(z)=\sum_{1\le n\le L}V_n z^n+O_{\alpha,c,r}(L^s).       \tag{5}
~~~
Indeed the bounded number of indices just below $L$ at which reductions might differ contribute $O(L^s)$ by (1). The entire reduced tail costs at most $p\sum_{n>L}e^{-Hn}=O_\alpha(L^s)$. This is a uniform bound also at nonreal arguments. The native series has radius $e^{-H}$ and along the positive radius
~~~math
       F(e^{-H-t})\asymp_{\alpha,c,r} t^{-s-1}\quad(t\downarrow0).
~~~
For each fixed $C>0$ and $0\le t\le C/L$, the finite-field series at $e^{-H-t}$ is comparable to $L^{s+1}$ and (5) has relative error $O_{\alpha,c,r,C}(1/L)$ by summing (1) over $L/2<n\le L$. These estimates concern radial growth. They do not imply a meromorphic continuation at the native radius.
