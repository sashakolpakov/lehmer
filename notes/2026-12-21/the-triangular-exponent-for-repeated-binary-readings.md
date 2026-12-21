# The triangular exponent for repeated binary readings

Let $\alpha$ be a nontorsion algebraic unit of degree $d$, minimal polynomial $P$ and log Mahler measure $H$. Write $\nu$ for the number of conjugates on the unit circle, counting both members of each complex pair. Let $`S_j(N)`$ be the **natural logarithm** of the number of distinct remainders of binary polynomials of length $N$ modulo $P^j$. Equivalently, count the distinct vectors

~~~math
      \left(\sum_{i=0}^{N-1}\epsilon_i i^r\alpha^i\right)_{0\le r\lt j},
                \qquad \epsilon_i\in\{0,1\}.
~~~

Here $0^0=1$. The readings of a difference are its Euler derivatives of orders zero through $j-1$ at $\alpha$. Their vanishing is equivalent to vanishing of its first $j$ Taylor coefficients there by triangularity and $\alpha\ne0$. Separability gives the remainder interpretation.

**Theorem.** Put $`B_j=j(j+1)/2`$. Uniformly for $jH\le1/200$ and all integers $N,j\ge1$,

~~~math
         \boxed{\displaystyle
             S_j(N)=jNH+B_j\nu\ln N+O(j^2d\ln(2jd)).}                 \tag{1}
~~~

The error constant is absolute. One may replace $\nu$ by the count in the closed annulus $`e^{-1/N}\le |z|\le e^{1/N}`$. In particular at $M=\lfloor(j+1)N/2\rfloor$ both growing terms cancel in

~~~math
                  S_j(M)-B_j S_1(N)=O(j^2d\ln(2jd)).                 \tag{2}
~~~

Indeed $`jM=B_j N+O(j)`$ and $0\le\ln(M/N)\le\ln(j+1)$. The [application in a prime cycle](one-radial-limit-for-two-counts-at-matched-lengths.md) uses the bounded error for a fixed polynomial. The uniformity in (1) also allows the polynomial and the order to vary.

## Packing one coordinate at a time

The [discriminant estimates (3)–(4)](a-uniform-count-at-all-degrees-for-binary-sums-with-neutral-conjugates.md#the-cost-of-close-pairs) give

~~~math
             \sum_{|\beta|\ne1}\ln^+\frac1{|\ln|\beta||}
                                  \ll d\ln(2d)                        \tag{3}
~~~

over the conjugates $\beta$. This proves the assertion about the annulus once (1) is proved.

Fix the coordinates of orders below $r$ and subtract one representative word in this fiber. For $`|\beta|>1`$, replace $i^r$ by $(i-N)^r$ at that embedding. The difference reading is unchanged because the lower differences vanish at every embedding. For $`|\beta|<1`$ keep $i^r$. At either type of nonneutral embedding the absolute value is bounded by

~~~math
       \max(1,|\beta|)^N
           \left(\frac{Cj}{\min(1,|\ln|\beta||)}\right)^{r+1}.
~~~

Indeed sum $`(h+1)^r e^{-h|\ln|\beta||}`$ over $h\ge0$, using $(h+1)^r\le r!\binom{h+r}{r}$. At each neutral embedding use $N^{r+1}$. By [norm packing (3)](the-joint-support-of-several-scalar-shifts.md#an-integer-matrix-on-the-coefficients) and (3) here, the log number of choices for the next coordinate is at most

~~~math
                NH+(r+1)\nu\ln N+O((r+1)d\ln(2jd)).
~~~

Sum over $`0\le r<j`$ for the upper bound.

## A large slice for the neutral coordinates

Write $D=jd$. The [volume bound (5)](an-exact-abel-bound-for-scalar-weighted-subset-sums.md#counting-prefixes-by-volume-with-an-endpoint-gain) gives $`S_j(N)\ge jNH`$. It proves the lower bound in (1) for $`N\le (C_0D)^{30}`$, with $`C_0`$ a sufficiently large absolute constant. Assume $N$ exceeds this cutoff. By [the separated list (5)](a-uniform-count-at-all-degrees-for-binary-sums-with-neutral-conjugates.md#the-cost-of-close-pairs), keep a conjugation-invariant list of $m$ neutral conjugates $\mu$ with mutual distances at least $N^{-1/2}$ and

~~~math
                        (\nu-m)\ln N\ll d\ln(2d).                     \tag{4}
~~~

If $m=0$ we are done. Throughout the rest of the proof $F$ denotes a bound of the form $(C D)^{Cj}$, where the absolute constant $C$ may increase at different occurrences.

Consider a real sequence

~~~math
   u_i=\sum_\mu p_\mu((N-i)/N)\mu^i,\qquad
   p_\mu(t)=\sum_{r=0}^{j-1} c_{\mu,r}t^r,\qquad
   \sum_{\mu,r}|c_{\mu,r}|^2=1,\qquad c_{\bar\mu,r}=\bar c_{\mu,r}.
~~~

In particular $`|u_i|\le\sqrt D`$ on $[0,N)$. On every interval $I$ of $L\ge N/(100D)$ consecutive indices there, we claim

~~~math
                           \sum_{i\in I}|u_i|^2\ge N/F.              \tag{5}
~~~

To see this, put $`a_\mu^2=\sum_{i\in I}|p_\mu((N-i)/N)|^2`$ and let $`b_\mu`$ be the continuous maximum modulus on the interval spanned by the arguments. On rescaling this interval to $[-1,1]$ the derivative is at most $`Cj^3 b_\mu`$. Indeed the cosine expansion of the polynomial at $\cos\theta$ has coefficients bounded by $`2b_\mu`$, and the derivative with respect to $\cos\theta$ of $\cos(k\theta)$ has modulus at most $k^2$ by $`|\sin(k\theta)|\le k|\sin\theta|`$. Thus total variation is at most $`Cj^3 b_\mu`$, and a fraction at least $c/j^3$ of the samples attain at least half the maximum, since $L\gg j^3$. Hence $`b_\mu^2\ll j^3 a_\mu^2/L`$.

For distinct $\mu,\eta$ sum by parts against the powers of $\mu\bar\eta$, whose partial sums have absolute value at most $2\sqrt N$. The corresponding cross term has absolute value at most

~~~math
                C\sqrt N\,j^3 b_\mu b_\eta
                      \le C'\sqrt N\,j^6 a_\mu a_\eta/L .
~~~

All cross terms together cost at most half $`\sum_\mu a_\mu^2`$, since $C' m j^6\sqrt N/L\le 1/2$ by the cutoff on $N$. At least one polynomial has a coefficient of size at least $D^{-1/2}$. Interpolating at $j$ equally spaced points of its continuous interval of length $(L-1)/N$ bounds each coefficient by $`F b_\mu`$. Indeed the numerator in each Lagrange basis polynomial has coefficient sum in absolute value at most $2^{j-1}$ and every denominator factor is at least $c/(Dj)$. For $j=1$ use the constant directly. Thus $`b_\mu\ge1/F`$ and the estimate on $`a_\mu`$ gives (5).

Now let $`v_i`$ be any real combination of the contracting rows $i^r\lambda^i$, with $\lambda$ a contracting conjugate and $`0\le r<j`$, using real and imaginary parts as needed. We have

~~~math
              \sum_{i\ge0}|u_i\mathbf 1_{i\lt N}-v_i|\ge N/F .        \tag{6}
~~~

For clarity, form the matrix with entries $`w_{N-1-i+k}`$ for $`0\le i,k<N`$. Its operator norm is at most $`\|w\|_1`$ by summing diagonals. The matrix for $v$ has rank at most $D$ by expanding the polynomials in $k$. The one for the truncated $u$ is lower triangular with norm at most $N\sqrt D$. Take $q=2(D+1)$ consecutive diagonal blocks of side $b=\lfloor N/q\rfloor$. In each use rows $2l,\ldots,3l-1$ and columns $0,\ldots,l-1$ in local numbering, with $l=\lfloor b/3\rfloor$. This rectangle has rank at most $jm$, since its entries have no truncation. Each difference from $2l$ through $2l+\lfloor l/2\rfloor-1$ occurs at least $l/2$ times. By (5) the squared Frobenius norm is at least $N^2/F$. Hence each block has operator norm $`a_0\ge N/F`$.

Compress to one pair of unit singular vectors in each block attaining this common norm. The compressed matrix has absolute determinant $`a_0^q`$ by triangularity. Bounding the first $D$ singular values by $N\sqrt D$ shows that the next is at least $`a_0^2/(N\sqrt D)\ge N/F`$. Subtracting the compressed matrix for $v$ cannot reduce the operator norm below this value, by the rank bound. This gives (6).

Use the space of Taylor coefficients at the contracting conjugates through order $j-1$, with conjugate symmetry, of real dimension $a\le D$. Let $T$ be multiplication by the variable on this space and $e$ the image of the constant one. Hermite interpolation gives cyclicity, and $`|\det T|=e^{-jH}`$ by the unit product formula. Set $`P_0(v)=\sum_{i\ge0} v_i T^i e`$. Its coordinate rows are in the span used for $`v_i`$ in (6).

Take an orthonormal real basis of the conjugate-symmetric coefficient arrays defining $u$, separately at each order $r$. Let $U$ have the resulting $k=jm$ rows $`u_i\mathbf 1_{i<N}`$. For the infinite real cube $`B=[-1,1]^{\mathbb N_0}`$ put $`Z=P_0(B)`$ and $`K=(P_0,U)(B)`$. Both bodies are compact by absolute convergence. The support of the slice of $K$ over zero in each unit direction is the distance in (6) minimized over the contracting rows, by duality for distance to a subspace of $\ell^1$. Thus this slice contains the ball of radius $N/F$. Taking midpoints gives a translate of half the ball over every point of $Z/2$. Inscribe a cube and absorb $\sqrt k$ into $F$ to obtain

~~~math
                          |K|\ge 2^{-a}|Z|(N/F)^k.                  \tag{7}
~~~

## Canceling the poles before rounding

The order-$`r`$ rows of $U$ must be rounded to accuracy $`O_{d,j}(N^{-r})`$. This is the source of the triangular exponent. Multiply these rows by $N^r$, writing $V$ for the resulting matrix. Its weights use the distance $N-i$ to the right endpoint. Put $\rho=1-1/(1000D)$ and

~~~math
     f(z)=\prod_{|\lambda|\lt1}
              \left(\frac{1-z/\lambda}{1-\bar\lambda z}\right)^j
           \prod_{\mu}
              \left(\frac{1-z/\mu}{1-\rho z/\mu}\right)^j
                =\sum_{h\ge0} f_h z^h ,
~~~

where the second product uses just the retained neutral nodes. The coefficients are real, $`f_0=1`$ and $f(T)=0$. On the unit circle the first product has modulus $e^{jH}$ and each individual neutral factor before taking powers has modulus at most $2/(1+\rho)$. Consequently

~~~math
        \|f\|_\infty\le e^{jH+1/1000}\le e^{0.006},
            \qquad \sum_{h\ge1} f_h^2\le e^{0.012}-1 .                \tag{8}
~~~

At any finite truncation of length $t\ge N$ use the unit lower triangular matrix $`C=(f_{i-l})_{0\le i,l<t}`$, where negative subscripts give zero. We claim **every entry of $VC$ is bounded by $F$**, independently of $t,N$. For the complex row at $\mu,r$, column $`l<N`$ and $`h_0=N-l`$ the entry is

~~~math
       \mu^l\sum_{h=0}^{h_0-1}(h_0-h)^r f_h\mu^h
          =\mu^l[z^{h_0}] f(\mu z)\frac{E_r(z)}{(1-z)^{r+1}} .       \tag{9}
~~~

Here $`\sum_{s\ge1}s^r z^s=E_r(z)/(1-z)^{r+1}`$, with $`E_0=z`$. Applying $`z\,d/dz`$ shows inductively that $`E_r`$ has degree at most $r+1$, nonnegative coefficients and $`E_r(1)=r!`$. Cancel $r+1$ of the $j$ numerator factors $1-z$ at the chosen node. The remaining complete factors have product bounded by $e^{0.006}$ on the circle by the same argument as (8). The exposed denominators cost at most $(1000D)^{r+1}$. Thus the coefficient has modulus at most $e^{0.006}r!(1000D)^{r+1}$ by circle integration. Columns $l\ge N$ vanish, and passing to the orthonormal real rows costs at most $\sqrt m$. This proves the claim.

For $Q$ equal to $100\sqrt k$ times this entry bound, use the matrix

~~~math
                    \begin{pmatrix}
                         C & 0\\ VC/Q & I_k
                    \end{pmatrix}.
~~~

It has squared column norms strictly below the diagonal at most $`e^{0.012}-1+10^{-4}<67/3200`$. For each $v\in B/32$ apply [triangular rounding (2)](../2026-12-19/a-dimension-independent-determinant-condition-for-binary-self-affine-sets.md#the-matrix-rounding-theorem) to its first $t$ entries extended by $k$ zeros. It gives signs $s$ on these first $t$ sites with $s-v=Cw$, $`\|w\|_\infty\le50`$, and $`\|V(s-v)\|_\infty\le51Q`$ by the last rows. Take a coordinatewise convergent subsequence for the signs and the bounded errors as $t$ tends to infinity. Then $`P_0(s-v)=0`$ by absolute convergence of the convolution against $T^i e$ and $f(T)=0$. In each of the $m$ rows of $U$ of order $r$ the error is at most $51Q N^{-r}$.

Truncate the signs after $N$ sites. The contracting error now lies in $T^N Z$, and the extra rows are unchanged. Each joint reading of those signs is determined by the polynomial remainder modulo $P^j$. The number of sign remainders is $`e^{S_j(N)}`$ by the affine change from bits. Covering $K/32$ by the error sets gives

~~~math
       32^{-a-k}|K|\le e^{S_j(N)-jNH}|Z|
                     \prod_{r=0}^{j-1}(102 Q N^{-r})^m .
~~~

Insert (7) and use $Q\le F$. Each order contributes $m\ln N$ from the slice and $rm\ln N$ from the accuracy. Hence

~~~math
                   S_j(N)\ge jNH+B_j m\ln N-O(j^2 d\ln(2jd)).
~~~

Equation (4) completes the proof.
