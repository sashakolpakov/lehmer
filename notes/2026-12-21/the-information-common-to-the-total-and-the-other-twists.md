# The information common to the total and the other twists

## The case of one independent row

Use the [prime-stride row theorem](rounding-the-number-of-independent-binary-rows.md#an-integer-from-two-ordinary-counts).
Thus $Q$ is prime, $2\le Q\le\exp(\sqrt m)$, the prime $p$ has bit length
$2Qm$, and $x$ has order greater than $\sqrt p$ in the prime field.
Let $`B_j`$ be the subset sums of $1,x^Q,\ldots,x^{Q(j-1)}$ and put
$`A_m=\sum_{i=0}^{Q-1}x^iB_m`$. Assume

~~~math
 t=\lfloor\sqrt m\rfloor,\qquad |B_t|\le 2^{t/150},\qquad
 e=\mathop{\mathrm{round}}\left(\frac{\ln|A_m|}{\ln|B_m|}\right)=1 .
~~~

Use a **uniform binary word** $f$ of length $N=Qm$, so all its
coefficients are independent fair bits. Let $\omega$ be a primitive
$Q$-th root of unity in any extension of $`\mathbb F_p`$. Define

~~~math
 Y_i=\sum_{a=0}^{m-1} f_{Qa+i} x^{Qa},\qquad
 S=f(x),\qquad T=\big(f(\omega^j x)\big)_{1\le j\lt Q}.
~~~

The row values $`Y_i`$ are identically distributed and independent.
Their law includes the multiplicities of binary descriptions.
Write $\mathcal H$ for Shannon entropy in nats and $\mathcal I$
for mutual information.

By the [common field and exact reduction](rounding-the-number-of-independent-binary-rows.md#a-common-field-and-exact-reduction-for-the-full-word)
and [recovery of the dimension](rounding-the-number-of-independent-binary-rows.md#recovering-the-dimension-by-counting),
for all sufficiently large $m$ there is a unit $\alpha$ reducing to
$x$ such that, for $\beta=\alpha^Q$,

~~~math
 K=\mathbb Q(\alpha)=\mathbb Q(\beta),\qquad d=[K:\mathbb Q]\lt t,\qquad
 \ln M(\beta)\le(\ln2)/150,\qquad Q\ll(\ln m)^3 .
~~~

Indeed the cited dimension $[\mathbb Q(\alpha):\mathbb Q(\beta)]$
equals $e$. Use the orders and conductor

~~~math
  O=\mathbb Z[\alpha],\qquad L=\mathbb Z[\beta],\qquad
  \mathfrak c=\{w\in O:wO\subseteq L\}.
~~~

Let $`h_1\mid\cdots\mid h_d`$ be the invariant factors of $O/L$,
including ones, and write

~~~math
 J(w)=\sum_{i=1}^d\ln\min(h_i,w),\qquad
 k=2\left\lfloor\frac{N}{2d}\right\rfloor,\qquad
 \lambda=\frac{\sqrt k}{4\sqrt{\ln(2N)}} .
~~~

Here $\lambda/(Q+1)\to\infty$ uniformly by the degree and stride
bounds above. In the following estimates all errors are uniform.

**Common information.** Both $S$ and $T$ determine the residue

~~~math
                    Z=f(\alpha)\bmod Q\mathfrak c .
~~~

There are $Q^d[O:L]^2$ elements in its ambient group. We have

~~~math
 \boxed{\displaystyle
 \mathcal I(S;T)\ \ge\ \mathcal H(Z)
 \ \ge\ d\ln Q + 2J\left(\sqrt{\lambda/Q}\right)-O(N^{-6}).}          \tag{1}
~~~

For a fixed unit and stride, as $m$ grows, the common residue
has entropy within $O(N^{-6})$ of the logarithm of the entire
group size. At $Q=2$ the argument of $J$ in (1) improves to
$\lambda/2$, and we have the identity

~~~math
          \mathcal I(S;T)=2\big(\mathcal H(S)-\mathcal H(Y_0)\big).
                                                                         \tag{2}
~~~

**Entropy gain for odd primes.** For $Q$ odd put
$\epsilon=(-1)^{(Q-1)/2}$. Then

~~~math
 \boxed{\displaystyle
  \mathcal H(S)-\mathcal H(Y_0)
    \ \ge\ \frac{d(Q-1)}{2Q}\ln(Q-\epsilon)
         +J\left(\frac{\lambda}{Q-\epsilon}\right)-O(N^{-6}).}         \tag{3}
~~~

This follows by using a matrix of signs with $Q$ outputs, each of
which has the entropy of the ordinary total. The degree term is
$(1/2+o(1))d\ln Q$ as $Q\to\infty$. The estimates restrict the
possible case $e=1$. They do not exclude it at a fixed prime stride.

## What the nontrivial twists retain

In characteristic zero let

~~~math
       X_i=\alpha^i\sum_{a=0}^{m-1}f_{Qa+i}\beta^a,\qquad
       S_*=\sum_i X_i=f(\alpha).
~~~

Each $`X_i`$ is in $\alpha^iL$. Reduction is injective on the possible
totals, individual rows and differences $`X_i-X_0`$ for $i>0$. Indeed
each difference of two values of one such reading is a signed word
of length $N$ at $\alpha$. If nonzero its log absolute norm is at
most $m\ln M(\beta)+d\ln(Qm)\lt\ln p$, by the displayed bounds on
$d,Q$ and $\ln M(\beta)$. Thus it cannot reduce to zero.

Fourier inversion over the extension of $`\mathbb F_p`$ identifies
$T$ with the vector of the $Q-1$ differences $`X_i-X_0`$ after
reduction. Two row vectors with the same nontrivial Fourier readings
differ by a constant vector, because $p$ does not divide $Q$.
Conversely a constant vector changes none of those readings.
By injectivity, $T$ therefore determines the differences in $K$.

If these differences agree for two words, all the $`X_i`$ change
by a common element of

~~~math
                     \bigcap_{i=0}^{Q-1}\alpha^i L=\mathfrak c .
~~~

Indeed $\alpha^Q$ is a unit of $L$, so the intersection is unchanged
if the exponents are negated. Also $`O=\sum_{i=0}^{Q-1}\alpha^iL`$,
which gives the displayed identity. Thus the corresponding totals
agree modulo $Q\mathfrak c$. Conversely $S$ determines $`S_*`$ and
hence this same residue. The chain rule now gives
$\mathcal I(S;T)\ge\mathcal H(Z)$.

The full vector $(S,T)$ determines all rows. When $Q=2$,
$T$ is the difference of the two rows with their multipliers.
Complementing every bit of the second row changes that difference
into the sum up to a fixed translation. Hence
$\mathcal H(T)=\mathcal H(S)$, proving (2).

## A bound for the most likely residue

For any finite abelian group $G$ generated by at most $D$ elements
write $`g_1\mid\cdots\mid g_D`$ for its invariant factors, and set

~~~math
              J_G(w)=\sum_i\ln\min(g_i,w),\qquad w\ge1.
~~~

Suppose a sum $U$ of independent fair bits times elements of $G$
has $k$ disjoint lists of $D$ positions, each list generating $G$.
Here $k,\lambda$ are as above, $D\le N$ and $N$ is sufficiently
large. Then

~~~math
        -\ln\max_z\Pr(U=z)\ge J_G(\lambda)-O(N^{-6}).                \tag{4}
~~~

We give the proof to handle unequal invariant factors. For
$\chi\in\widehat G$ write $`\chi(v)=\exp(2\pi i\theta_\chi(v))`$.
By Fourier inversion the largest atom is at most the average over
$\chi$ of the product of $`|\cos(\pi\theta_\chi(v))|`$ over all
positions. Discard other positions and use Hölder with exponent
$k$ on the $k$ list products. It suffices to bound the average
of the $k$-th power of one list product.

For a list $`v_1,\ldots,v_D`$ let $`e_i`$ be the order of $`v_i`$ modulo
the subgroup generated by its predecessors. Conditional on the
preceding character values, the next phase is uniform on a translate
of $`\{a/e_i:0\le a\lt e_i\}`$ modulo one. Indeed the characters
trivial on the preceding subgroup give all characters of the cyclic
subgroup generated by the next image in the quotient, with equal
multiplicity. This also follows from character orthogonality, since
the mean of the $b$-th power is zero unless $`e_i`$ divides $b$.

The function $\cos^k(\pi v)$ is one-periodic with nonnegative
Fourier coefficients since $k$ is even. Its average over any
translate of an order $s$ subgroup is at most its unshifted average.
This last average satisfies

~~~math
 \frac1s\sum_{a=0}^{s-1}\cos^k(\pi a/s)
    \le\frac1s\left(1+2\sum_{a\ge1}\exp(-2ka^2/s^2)\right)
    \le\frac{1+O(N^{-8})}{\min(s,\lambda)} .                         \tag{5}
~~~

In the Gaussian bound we used
$`|\cos(\pi v)|\le\exp(-2\mathop{\mathrm{dist}}(v,\mathbb Z)^2)`$,
by integrating the logarithmic derivative on $[0,1/2)$. For
$s\le2\lambda$ the first exponential in the tail is at most
$(2N)^{-8}$ and the remaining terms have a geometric bound.
For $s>2\lambda$, integration bounds the first expression on the
right by $1/s+\sqrt{\pi/(2k)}\le1/\lambda$.

Successive conditioning, starting with the last position, bounds
the list average by
$`(1+O(N^{-8}))^D\prod_i\min(e_i,\lambda)^{-1}`$.
The product of the largest $r$ of the $`e_i`$ is at most the
product of the largest $r$ invariant factors of $G$. Indeed
retaining only those $r$ positions cannot reduce their successive
orders, and the order of any $r$-generated subgroup is at most
that product. For the latter fact, on a prime component at $\ell$,
the dimension of the elements killed by $\ell$ in $\ell^a$ times
the subgroup is at most $r$ and at most the corresponding ambient
dimension. Sum over $a\ge0$ to bound its log order in base $\ell$.
The full products agree, both equaling $`|G|`$.
Subtracting the excess above $\ln\lambda$ from the two log totals
therefore gives

~~~math
                    \sum_i\ln\min(e_i,\lambda)\ge J_G(\lambda).
~~~

Indeed the excess is the maximum over $r$ of the log product of
the largest $r$ entries minus $r\ln\lambda$, including $r=0$.
This proves (4).

## The two copies of the order index

For any exact sequence of finite abelian groups
$`0\to G_1\to G\to G_2\to0`$ and $a,b\ge1$,

~~~math
                 J_G(ab)\ge J_{G_1}(a)+J_{G_2}(b).                  \tag{6}
~~~

The largest order of an $r$-generated subgroup of $G$ is the product
of its largest $r$ invariant factors, padding by ones. Its image in
$`G_2`$ and its intersection with $`G_1`$ are each generated by at most
$r$ elements, by the structure theorem for finite abelian groups.
Thus that largest order is at most the product of the corresponding
two bounds. Taking the maximum of the log excess as above proves (6).

For the conductor there is an exact sequence

~~~math
           0\longrightarrow L/\mathfrak c
             \longrightarrow O/\mathfrak c
             \longrightarrow O/L\longrightarrow0 .
~~~

The end groups are dual. To see this directly let $\rho$ be the
coefficient of $\beta^{d-1}$ in the power basis of $K$. The pairing
$(u,v)\mapsto\rho(uv)$ on $L$ has integral matrix with ones on the
antidiagonal and zeros above it, hence $L$ is its own dual lattice.
The dual of $O$ for this pairing is $\mathfrak c$. In fact
$\rho(wO)\subseteq\mathbb Z$ implies $\rho(wzL)\subseteq\mathbb Z$
for all $z\in O$, or $wO\subseteq L$, and the reverse is immediate.
Pairing modulo one therefore gives the claimed duality, including
$[O:\mathfrak c]=[O:L]^2$. Also

~~~math
 \begin{aligned}
 J_{O/(Q\mathfrak c)}(\lambda)
   &=d\ln Q+J_{O/\mathfrak c}(\lambda/Q)
   \\ &\ge d\ln Q+2J\left(\sqrt{\lambda/Q}\right).
 \end{aligned} \tag{7}
~~~

The equality follows by multiplying the diagonal entries in Smith
normal form by $Q$. The inequality is (6). At $Q=2$ we have
$O=L+\alpha L$ and $\mathfrak c=L\cap\alpha L$. Thus
$O/\mathfrak c$ is the direct sum of $L/\mathfrak c$ and
$\alpha L/\mathfrak c$, the latter isomorphic to $O/L$.
In this case the term in the first line is exactly
$d\ln2+2J(\lambda/2)$.

Every $d$ consecutive powers of $\alpha$ are a basis of $O$ because
$\alpha$ is a unit. Hence $`S_*`$ reduced modulo $Q\mathfrak c$
has the required $k$ disjoint generating lists. Now (4) and (7)
prove (1), since Shannon entropy dominates minus the logarithm of
the largest atom.

## Simultaneous sign readings

Let $M$ be any nonsingular $Q$ by $Q$ matrix with entries in
$`\{-1,1\}`$. Let $`s_M`$ be the largest Smith invariant of $M$.
For $`s_M\le\lambda`$ we have

~~~math
 \boxed{\displaystyle
 \mathcal H(S)-\mathcal H(Y_0)
 \ \ge\ \frac dQ\ln|\det M|+J(\lambda/s_M)-O(N^{-6}).}                \tag{8}
~~~

Indeed put $`\Lambda=\bigoplus_{i=0}^{Q-1}\alpha^i L\subseteq O^Q`$.
The law of $`M(X_i)_i`$ is supported on $M\Lambda$. Its joint entropy
is $`Q\mathcal H(Y_0)`$ by independence and invertibility. Each marginal
is a translate of the law of $`S_*`$ by complementing the bits with
negative signs. In particular each marginal has entropy $\mathcal H(S)$.

The relative entropy of this joint law against the product of its
marginals equals $`Q(\mathcal H(S)-\mathcal H(Y_0))`$. It is at least
minus the log probability of $M\Lambda$ under that product law, by
conditioning the comparison law on $M\Lambda$ and using nonnegativity
of relative entropy. To bound the latter probability, reduce independent
copies of $`S_*`$ modulo $M\Lambda$, one copy in each coordinate.
The fixed translations only specify which residue is needed.
There are $k$ disjoint lists of $Qd$ generators in the quotient,
using $d$ consecutive positions in each copy for each list. Apply
(4) with $G=O^Q/M\Lambda$ and $D=Qd\le N$.

The intermediate lattice $MO^Q$ gives

~~~math
             0\longrightarrow O^Q/\Lambda
              \stackrel{M}{\longrightarrow} G
              \longrightarrow O^Q/MO^Q\longrightarrow0 .
~~~

The first group consists of $Q$ copies of $O/L$ since multiplication
by $\alpha$ preserves $O$. The last group has order $`|\det M|^d`$
and exponent $`s_M`$ by taking a basis of $O$. Therefore (6) gives

~~~math
             J_G(\lambda)\ge QJ(\lambda/s_M)+d\ln|\det M| .
~~~

Division by $Q$ proves (8).

For odd $Q$ use the quadratic character $\chi$ on $`\mathbb F_Q`$
with $\chi(0)=0$. Set $`C_{ij}=\chi(i-j)`$ and $M=I+C$.
Writing $U$ for the matrix of ones, we have

~~~math
           C^\top=\epsilon C,\qquad CU=0,\qquad
                       CC^\top=QI-U .
~~~

The diagonal entries of $CC^\top$ are $Q-1$. For distinct $i,j$
the ratio $(i-k)/(j-k)$ ranges once over the field except one
as $k$ ranges over the field except $j$, so the off-diagonal sum
is $-1$. Hence

~~~math
        M(I-C+\epsilon U)=(1-\epsilon Q)I,\qquad
        |\det M|=(Q-\epsilon)^{(Q-1)/2}.
~~~

For the determinant, $M$ acts by one on constants, and on their
orthogonal complement $M(I-C)=(1-\epsilon Q)I$.
The restriction of $C$ has the two eigenvalues
$\pm\sqrt{\epsilon Q}$ with equal multiplicity by trace zero
and $C^2=\epsilon Q I$ there. The integral inverse formula gives
$`s_M\mid Q-\epsilon`$, so (8) yields (3).

Thus the common residue and the sign readings give necessary entropy
gains at $e=1$. The index term can vanish, and even the full degree
term can be small compared with the log count of one row at large
width. The fixed-stride exclusion remains open.
