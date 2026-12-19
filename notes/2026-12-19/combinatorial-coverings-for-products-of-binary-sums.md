# Combinatorial coverings for products of binary sums

We give two lower bounds on the fraction of products caught by a translate of a longer word. The first uses ordinary integer convolution. The second uses the geometry of polynomial remainders and has no extra logarithmic factor in its alphabet size.

Take $x\ne0$ modulo an odd prime $p$ and a width $n$. Put

~~~math
 B=\left\{\sum_{i=0}^{n-1} b_i x^i:b_i\in\{0,1\}\right\},\qquad
 C=B+x^n\cdot B,\qquad S=\ln|B|,\qquad Q=2S-\ln|C|.
~~~

Use $U=(B-B)(B-B)$ for all products with signed digits in both factors. Write $LC$ for the sums on the first $2n$ powers with digits zero through $L$. For independent $a,b$ uniform on the distinct readings in $B$ let

~~~math
                     P(L)=\max_z\Pr(ab\in z+LC).
~~~

This gives a lower bound for [the product test](how-often-a-product-fits-in-a-longer-word-at-the-original-prime-width.md#the-test-in-the-prime-field). Both covering arguments apply to every law supported in $U$, including the product $(a-u)(b-v)$ for any fixed $u,v\in B$.

## A small code for the exceptional positions

**Theorem 1.** For integers $1\le r\le n$, put $u=\ln(en/r)$ and $L_r=\lceil c n\sqrt{u/r}\rceil$ for a sufficiently large absolute constant $c$. The entire set $U$ is covered by $\exp(O(ru))$ translates of $L_r C$. In particular

~~~math
                       \ln P(L_r)\ge-O(ru).                            \tag{1}
~~~

For $1\le A\le n$, some integer

~~~math
                 L\ll \frac{n\ln(en/A)}{\sqrt A}
                       \quad\text{satisfies}\quad P(L)\ge e^{-A}.     \tag{2}
~~~

Indeed take $r=\lfloor c_1 A/\ln(en/A)\rfloor$ for a sufficiently small absolute $c_1>0$. When $r\ge1$ we have $r\ge c_1 A/(2\ln(en/A))$ and $u\ll(1+\ln(1/c_1))\ln(en/A)$. If $r=0$ use $L=2n$ by convolution.

### Sampling Fourier vectors and rounding the excess

Take two signed strings $a_j,b_j$ padded with zeros to length $N=2n$. Their ordinary convolution agrees with their circular convolution of length $N$. With $\zeta=e^{2\pi i/N}$ and $\widehat a_h=\sum_j a_j\zeta^{-hj}$, and likewise for $b$, its coefficients satisfy

~~~math
 c_t=\frac1N\sum_h\widehat a_h\widehat b_h\zeta^{ht},\qquad
               \frac1N\sum_h|\widehat a_h\widehat b_h|\le n.          \tag{3}
~~~

The inequality follows by Cauchy–Schwarz and Parseval. Taking real parts expresses $c/(2n)$ in the convex hull of zero and the signed real and imaginary parts of the $N$ Fourier vectors.

Choose $r$ independent vectors with this expectation and let $z$ be their average times $2n$. There are at most $\binom{4N+r}r=\exp(O(ru))$ averages by counting multiplicities. For each coordinate and $a>0$,

~~~math
                  \Pr(|z_t-c_t|\ge a)\le2\exp(-ra^2/(8n^2)).
~~~

Indeed the log moment generating function of a centered variable supported in an interval of length two has second derivative at most one by the variance bound for every exponential tilt. Apply the resulting quadratic bound to the sum and optimize the exponential Markov inequality.

Put $D=\lceil 8n\sqrt{u/r}\rceil$ and round each $z_t$ to a nearest integer $v_t$ with fixed tie breaking. Encode

~~~math
 h_t=\mathop{\mathrm{sgn}}(c_t-v_t)\left\lfloor |c_t-v_t|/D\right\rfloor .
~~~

For integers $k\ge1$, $|h_t|\ge k$ requires $|z_t-c_t|\ge kD/2$, so $\Pr(|h_t|\ge k)\le 2e^{-2k^2u}$. Thus $\mathbb E\sum_t|h_t|\ll n e^{-2u}\ll r$. Some choice has $\sum_t|h_t|\le C_1r$. The number of such integer vectors is at most $\binom{2N+\lfloor C_1r\rfloor}{\lfloor C_1r\rfloor}=\exp(O(ru))$ by recording positive and negative parts. The residual $c-v-Dh$ lies in the integer box $[-D,D]^N$. Translating its lower corner to zero and evaluating proves (1). Encoding exceptional positions avoids a union bound over the $2n$ sites.

## Covering products in the remainder space

Take a monic integer polynomial $F$ of degree $1\le d\le 2n$ with $F(0)\ne0$ and $F(x)=0$ in the field. In the power basis of $\mathbb Z[Y]/(F)$ let $v_t$ represent $Y^t$ and put

~~~math
       Z=\sum_{0\le t<2n}[-1/2,1/2]v_t,\qquad V=\mathop{\mathrm{vol}}Z .
~~~

Volume uses the integral basis. Reducible polynomials and repeated roots are allowed.

**Theorem 2.** All signed product remainders before reduction are covered by $e^{O(d)}$ balls of radius $O(n)$ in the Lewis metric at width $2n$. For every integer $L\ge1$,

~~~math
 \boxed{\begin{aligned}
     |U-LC|&\le V\,e^{O(d)}\left(L+\frac n{\sqrt d}\right)^d,
       \\ P(L)&\ge\frac{|LC|}{V}\,e^{-O(d)}
                                      \left(L+\frac n{\sqrt d}\right)^{-d}.
 \end{aligned}}                                                       \tag{4}
~~~

Indeed each product belongs to $|LC|$ translates of the target, with all translation parameters in $U-LC$. The scale $n/\sqrt d$ comes from dividing the covering radius by the ordinary radius of the digit body.

### The weights near each endpoint

Use [the Lewis metric](lifting-masks-at-the-actual-log-support.md#a-metric-for-the-entire-word) for the first $2n$ powers,

~~~math
  B_* =\sum_{t<2n}v_t v_t^{\mathsf T}/\omega_t,\qquad
  w_t=B_*^{-1/2}v_t,\qquad
                    \|w_t\|_2=\omega_t .
~~~

The weights lie in $(0,1]$, sum to $d$, and decrease weakly on old columns when columns are added. They are invariant under a common invertible linear change of basis. Also $`\|\sum_t z_tw_t\|_2\le\sqrt d`$ for $|z_t|\le1$, since the matrix with columns $w_t/\sqrt{\omega_t}$ has orthonormal rows. The [weighted minor estimate (5)](all-ideals-at-a-single-slow-binary-word.md#volume-after-identifying-native-readings) gives $`\sqrt{\det B_*}\le V`$. These facts apply with $F(0)\ne0$ since the columns span, every column is nonzero and the shift is invertible over the reals.

Whenever $1\le m\le\min(t+1,2n-t)$,

~~~math
                          \omega_t\le d/m .                            \tag{5}
~~~

For $m<d$ this is immediate. Otherwise one can embed a list of $m$ consecutive powers inside the full word with position $t$ at **each** of the $m$ possible offsets. All those lists have the same weights in their own coordinates by the change of basis given by shifting. Thus $\omega_t$ is at most every weight of a length-$`m`$ list, and hence at most their average.

### Short transforms at the ends of the product

In the normalized coordinates with columns $w_t$, all product remainders are of the form

~~~math
          C_2 n\sum_i a_i u_i,\qquad
          \sum_i |a_i|\le1,\qquad \sum_i\|u_i\|_2^2\le C_3 d^2,        \tag{6}
~~~

for a single list of real vectors $u_i$ and absolute constants. The last coefficient at $2n-1$ of any product is zero.

On the left half $0\le t<n$ assign $t$ to the dyadic block $m\le t+1<2m$. On the right half $n\le t\le2n-2$ do the same with $t'=2n-2-t$ in place of $t$. Every block has at most $m$ sites and satisfies (5). The left block depends only on the first $\min(2m,n)$ digits of each factor. Reversing the two strings gives the right block in the same way.

For each block $I$ apply (3) to these shortened strings with transform length $4m$. The sum of absolute Fourier coefficients after inversion is at most $2m$. Consequently $\sum_{t\in I}c_t w_t$ is a real linear combination with sum of absolute coefficients at most $3m$ of the real and imaginary parts of

~~~math
           \sum_{t\in I} e^{2\pi i h t/(4m)} w_t
                      \qquad (0\le h<4m)
~~~

on the left, with $t'$ replacing $t$ on the right. By orthogonality the sum of squared norms of these real vectors is

~~~math
           4m\sum_{t\in I}\|w_t\|_2^2\le4d^2 .
~~~

Multiply the vectors of each block by $\sqrt{m/n}$ and divide their coefficients by this factor. Summing over at most two blocks at each dyadic scale costs $O(d^2)\sum_m m/n=O(d^2)$ in squared norms and $O(1)\sum_m\sqrt{nm}=O(n)$ in absolute coefficients. This proves (6).

### Rounding with one cost for every vector

For a combination in (6) discard zero vectors and write $`l_i=\|u_i\|_2`$. Round $a_i l_i^2$ independently to adjacent integers $b_i$ with unchanged mean. The rounded variable has mean absolute value $|a_i|l_i^2$ and variance at most $|a_i|l_i^2$. Thus

~~~math
 \mathbb E\left(\sum_i\frac{|b_i|}{l_i^2}
     +\left\|\sum_i(a_i-b_i/l_i^2)u_i\right\|_2^2\right)\le 2 .
~~~

Take an outcome with the expression at most two. The number of possible integer vectors with the first cost at most two is at most

~~~math
      e^{2d}\prod_i\left(1+\frac2{e^{d/l_i^2}-1}\right)
      \le \exp\left(2d+\frac2d\sum_i l_i^2\right)=e^{O(d)} .
~~~

This bounds the number of centers needed for (6) with radius $O(n)$.

Subtract a native reading with digits zero through $L$ and add the half-open unit cell of the power basis. This enlarges each radius by at most $(L+1)\sqrt d$ since the first $d$ columns give the basis. Different integral remainders have disjoint cells. The volume of a Euclidean ball of radius $r$ in dimension $d$ is at most $(C_4 r/\sqrt d)^d$, for example by integrating a Gaussian. Undo the linear change of variables, of inverse Jacobian $`\sqrt{\det B_*}\le V`$, and reduce at $x$. This proves (4).

## The consequence at the original prime width

Use the [selected prime experiment](how-often-a-product-fits-in-a-longer-word-at-the-original-prime-width.md#the-test-in-the-prime-field) with $n=2^j$ the bit length of $p$ and $x$ of order at least $n$. Here are the assumptions needed for the sharper application. Suppose $F$ is the minimal polynomial of a unit $\alpha$ reducing to $x$, with $H=\ln M(\alpha)$. Assume

~~~math
 \begin{aligned}
     &S=o(n),\qquad Q\gg n(\ln j)^3/j^4,\qquad H\le S/n,
     \\ &d=o(Q),\qquad d\ln(2n)=o(S),\qquad
                  \ln V\le 2S-Q+o(Q).
 \end{aligned}                                                        \tag{7}
~~~

The [irreducible selection (1), (2) and volume formula (5)](selecting-an-irreducible-polynomial-at-the-original-prime-width.md) give these assumptions at infinitely many widths under failure of uniform growth. Indeed its log volume at $2n$ is $2nH+S-nH+o(Q)=2S-Q+o(Q)$. The [finite congruence test](native-coverings-for-products-of-two-binary-words.md#a-finite-congruence-test-for-products) gives another application of (4) when the relevant divisor can depend on $L$.

Under these assumptions, uniformly for $1\le L\le n$,

~~~math
 \boxed{\begin{aligned}
   \ln\Pi(L)\ge\ln P(L)
       &\ge -d\ln^+\left(\frac{n}{L\sqrt d}\right)-o(Q),
        \\ Q&\le d\ln(n/\sqrt d)+o(Q),
        \qquad d\ge(2-o(1))\frac Q{\ln n}.
 \end{aligned}}                                                       \tag{8}
~~~

To check the first line put $q=\lfloor(L+1)/2\rfloor$. Scale each of the $|C|$ distinct readings by $q$ and add arbitrary digits in $[0,q-1]$ on the first $d$ sites. All digits are at most $2q-1\le L$. In characteristic zero the extra digits are recovered modulo $q$ in the integral power basis. This also works at the given prime. Indeed any nonzero difference between two proposed native readings has absolute norm at most

~~~math
                     (2nL)^d\exp(2nH)\lt p
~~~

by (7), so every equality lifts. Thus $|LC|\ge |C|q^d$, and (4) proves the first line.

For the second line use the [product cardinality bound (2)](products-of-two-ordinary-binary-sums-at-every-prime.md#the-quantitative-estimates), which gives $\ln|BB|\ge 2S-o(Q)$ at order at least $n$. The error $O(\ln(2+S))$ is negligible by (7). Now (4) with $L=1$ bounds $|BB|$ from above since $0\in C$. This gives the stated bound on $Q$. In particular $d\gg Q/\ln n$, so $\ln d=\ln n-O(\ln j)$ by the size assumption on $Q$. Substitution proves the final estimate.

### Where the probability becomes large

Fix $0<\epsilon<1/2$. Write $L_\epsilon$ for the least positive integer with $\Pi(L_\epsilon)\ge\exp(-\epsilon Q)$. Under (7),

~~~math
 \boxed{\displaystyle
      \frac{(1-2\epsilon-o(1))Q}{d}
         \le \ln L_\epsilon
         \le \ln(n/\sqrt d)-\frac{(\epsilon-o(1))Q}{d}.}               \tag{9}
~~~

For the lower bound use the [translated product energy estimate](how-often-a-product-fits-in-a-longer-word-at-the-original-prime-width.md#from-cardinalities-to-the-probability). Its square-count argument needs only order at least $n$, $S=o(n)$ and $\ln(2+S)=o(Q)$ here. This gives $2\ln\Pi(L)\le\ln|LC|-2S+o(Q)$. By the power basis cell bound, $|LC|\le (L+1)^d V$, so the lower bound follows. For the upper bound take the ceiling of $(n/\sqrt d)\exp(- (\epsilon-\delta) Q/d)$ in (8) with $0<\delta<\epsilon$ and let $\delta$ decrease to zero. The quantity rounded up is greater than one eventually by the second line of (8), and the log rounding error is $O(1)=o(Q/d)$.

If $d=(2+o(1))Q/\ln n$, the lower and upper limits of $\ln L_\epsilon/\ln n$ as the width tends to infinity both tend to $1/2$ as $\epsilon$ decreases to zero. At any degree covered by (7), $L=\lceil n/\sqrt d\rceil$ suffices for a suitable translate to catch a fraction at least $\exp(-o(Q))$. The upper bound in the selected prime experiment concerns much smaller alphabets. Proving a sufficiently large fraction for those alphabets remains open.
