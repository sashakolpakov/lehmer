# Ordinary binary entropy from mean character alignment on signs

Let $v_1,\ldots,v_m$ lie in an abelian group, and let $W$ be the sum of these elements with independent fair binary coefficients. For each equally likely target $`a\in\{0,1\}^m`$ choose a character $\chi_a$. Define its mean alignment by
~~~math
 b=\frac1m\mathbb E_a\sum_{j=1}^m(-1)^{a_j}\mathop{\mathrm{Re}}\chi_a(v_j).
~~~
With $h(t)=-t\ln t-(1-t)\ln(1-t)$, continuously extended to zero and one, the Shannon entropy in nats satisfies the finite inequality
~~~math
                    H(W)\ge m\big[\ln2-h((1-b)/2)\big].                \tag{1}
~~~
In particular the right side lower bounds the logarithm of the number of ordinary subset sums. On the original list $v_j=x^{j-1}$ in a prime field, this holds at every prime and every multiplier. Each character can be chosen by maximizing the real signed trigonometric sum over the $p$ frequencies. A mean signed correlation $b>0$ then gives exponential support with exponent at least $b^2/2$ by the binary entropy inequality. Earlier random-sign estimates used comparison constants and the size of a dissociated sublist. [Mean supremum and dissociation](../2026-12-09/one-sign-sequence-measures-dissociation-on-every-original-prime-word.md)

If **each** target admits a character with alignment at least $1-\xi$, where $0\le\xi\le1$, every Rényi entropy with $1<q\le\infty$ satisfies
~~~math
 \frac{H_q(W)}m\ge\ln2-\frac{2q-1}{q-1}(\xi/2)^{q/(2q-1)}.           \tag{2}
~~~
At $q=2$ the loss per bit is at most $3(\xi/2)^{2/3}$, and at $q=\infty$ it is at most $\sqrt{2\xi}$. In particular (2) bounds the largest individual fiber.
We apply these two bounds to the native root-of-unity sum, then transfer the support estimate to every generator on the retained primes. This gives an explicit dependence on the ratio of order to word length.

## The Walsh basis and the entropy of the actual output

In the Hilbert space of functions on the fair bit cube with probability inner product, form the unit vector $f_a(\epsilon)=\chi_a(W(\epsilon))$. A measurement in the orthonormal Walsh basis has random label $B$ with probabilities equal to the squared Walsh coefficients of $f_a$. Conditional on $a$ its coordinates are independent, since $f_a$ is a product over the input bits. The probability that coordinate $j$ disagrees with $a_j$ is $(1-(-1)^{a_j}\mathop{\mathrm{Re}}\chi_a(v_j))/2$. If $A$ is the uniform target, $H(A\mid B)\le H(A\oplus B)\le m h((1-b)/2)$ by subadditivity and concavity. Thus the mutual information $I(A;B)$ is at least the right side of (1).

Let $`\rho=2^{-m}\sum_a f_a f_a^*`$ be the averaged rank-one density matrix. In the basis of normalized nonempty endpoint indicators, its diagonal is precisely the law of $W$, because $f_a$ is constant of modulus one on each fiber. The states are supported in the span of this basis. Holevo's bound gives $I(A;B)\le S(\rho)$, where $S$ is the von Neumann entropy. The diagonal law is obtained from the eigenvalue law by the doubly stochastic matrix of squared basis overlaps. Thus $S(\rho)\le H(W)$, proving (1). [Holevo's theorem, Watrous, Theorem 5.49](https://cs.uwaterloo.ca/~watrous/TQI/TQI.double.5.pdf)

## The Fourier matrix on one Hamming shell

Let $D=2^m$ and form the $D$-by-$`D`$ matrix $T$ whose column at $a$ is $f_a$ in the Walsh basis. In this basis $`\rho=TT^*/D`$. Let $T_k$ keep only the entries whose row differs from the column in exactly $k$ coordinates. In a given column, the mismatch probabilities $p_j$ sum to at most $m\xi/2$. Its squared norm on shell $k$ is at most $B_k=(m\xi/2)^k/k!$: sum the products of $p_j$ over $k$-subsets and bound the elementary symmetric polynomial by the power of the sum divided by $k!$. Take $B_0=1$. Each row of this shell has at most $M_k=\binom mk$ entries. By Cauchy–Schwarz on each row and then summation, $`\|T_k v\|_2^2\le M_k B_k\|v\|_2^2`$. Also the sum of the squared singular values divided by $D$ is at most $B_k$ by the column bound.

Write $`\|T\|_{s,D}`$ for the $s$-norm of the singular values using normalized counting measure. Interpolation between the second-moment and maximum bounds, followed by the triangle inequality, gives
~~~math
 \|T\|_{2q,D}\le\sum_{k=0}^m B_k^{1/2} M_k^{(1-1/q)/2}
       \le\sum_{k\ge0}(z^k/k!)^u,\qquad
 u=1-1/(2q),\quad z=m(\xi/2)^{q/(2q-1)}.
~~~
For $u<1$ and any $b>1$, Hölder bounds the series by $e^{buz}(1-b^{-u/(1-u)})^{-(1-u)}$. For $u=1$ it equals $e^z$. Take $t$ independent copies of the word in a direct sum of the ambient group. The characters can be chosen as the products of the selected characters of the copies. The alignment condition holds for all $tm$-bit targets, $z$ becomes $tz$, and the Fourier matrix becomes $T^{\otimes t}$ with normalized Schatten norm $`\|T\|_{2q,D}^t`$. Taking $`t`$th roots, then $t\to\infty$ and $b\downarrow1$, gives $`\ln\|T\|_{2q,D}\le uz`$.

The endpoint probabilities are the diagonal of $\rho$ in the endpoint basis extended by an orthonormal basis of its orthogonal complement. By convexity their $`q`$th power sum is bounded by $`\mathop{\mathrm{tr}}\rho^q=D^{1-q}\|T\|_{2q,D}^{2q}`$. Combining these inequalities proves (2) for finite $q$. Letting $q\to\infty$ proves the peak bound.

## A short fraction of a cycle

For $n\ge2$, a primitive complex $`r`$th root $\zeta_r$, and a nonempty $m$-site mask $J\subset[0,n)$, set $W_J=\sum_{j\in J}\epsilon_j\zeta_r^j$. Put $f=r/n$. For sufficiently large $f$ the character interpolation theorem on this interval supplies alignment $1-K/P$ for every prescribed sign vector on $J$, where $P=\lfloor\ln(f/2)/4\rfloor$ and $K$ is absolute. In that theorem choose coefficients zero off $J$. Hence, uniformly,
~~~math
 \begin{aligned}
 m\ln2-H(W_J)&\ll m\,\frac{\ln\ln f}{\ln f},\qquad
 m\ln2-H_q(W_J)\ll_q m (\ln f)^{-q/(2q-1)}\quad(1\lt q\le\infty) .
 \end{aligned}
\tag{3}
~~~
The earlier interpolation proof obtained a peak-entropy loss $m h(4/\ln(P/K))+O(1)$. The exponent at $q=\infty$ in (3) is $1/2$. A previous matrix bound for arbitrary digit alphabets, used with two digits and this interpolation loss, gives an exponent $1/3$ from maximum absolute row and column sums. [Digit-cube matrix estimate](../2026-12-15/the-sharp-wide-digit-entropy-of-distinct-roots-of-unity.md#a-fourier-matrix-for-the-digit-cube) [Character interpolation on an interval](../../research/lehmer-mahler-measure/near-full-binary-entropy-for-prefixes-of-high-order-roots-of-unity.md#choosing-the-phases-on-a-short-interval)

Here is an exceptional-prime bound for the full original support. In the dyad $X=2^{n-1}<p<2X$ choose an order cap $R\ge f n$, with $f$ sufficiently large. Set $D=h(K/(2P))$ using the preceding definition of $P$ at this lower ratio, with $P>K$. For any $t\ge\ln2$, the number of primes in the dyad where **some** $x$ of order $fn\le r\le R$ has $\ln Y_n(x)\le n(\ln2-D)-t$ is at most
~~~math
    \frac{2R^2\ln(2n)}{\ln X}\exp\big(n(\ln2-D)-t\big).
\tag{4}
~~~
In particular for each small $\varepsilon>0$, one can take $f=\exp(C\ln(1/\varepsilon)/\varepsilon)$ with an absolute constant $C$, so that at all orders from $fn$ to any $R=X^{o(1)}$ we have $\ln Y_n(x)>(\ln2-\varepsilon)n$ outside $X^{1-\varepsilon/\ln2+o(1)}$ primes. Small-totient orders in this interval are included. The cap and prime exceptions matter.

Indeed, at each order choose one word per distinct native endpoint, and take the uniform law on these representatives. Its native collision probability is at most $\exp[-n(\ln2-D)]$ by (1). For any two distinct representatives the log absolute norm of their nonzero difference at $\zeta_r$ is at most $\varphi(r)\ln(2n)$. Each prime where the two values merge under any order-$`r`$ reduction divides that norm. Thus the sum over the dyadic primes of the maximum over generators of the excess collision probability is at most $\varphi(r)\ln(2n)/\ln X$. When $Y_n(x)\le T=\exp(n(\ln2-D)-t)$ the reduced collision probability is at least $1/T$ by Cauchy–Schwarz, so the excess is at least $1/(2T)$. Sum in $r$ to obtain (4). For the last assertion choose $C$ large enough to have $D\le\varepsilon/2$ and use $t=(\varepsilon-D)n$. [Cyclotomic transfer](../2026-12-17/the-least-ordinary-binary-support-at-a-prescribed-order-ratio.md)

On a density-one set at subpower orders, the Shannon and collision bounds in (3) transfer to **all** nonempty masks with an additive $o(m)$ loss by simultaneous ordinary-mask comparison. A uniform lower bound on the mean alignment at every prime in the unbounded small-totient order range remains open. [Simultaneous transfer](../2026-12-16/binary-entropy-after-arbitrary-erasures-at-subpower-orders.md)
