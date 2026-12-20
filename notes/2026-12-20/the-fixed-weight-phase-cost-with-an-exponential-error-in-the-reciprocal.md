# The fixed weight phase cost with an exponential error in the reciprocal

Let $p$ be an $n$-bit prime and let $x$ have order at least $n$ modulo $p$. Use

~~~math
 T_i(a)=\|a x^i/p\|,\qquad S_m(a)=\sum_{0\le i\lt m} T_i(a),\qquad
 F_m(b)=-\ln\left(\frac1p\sum_{a\bmod p}e^{-b S_m(a)}\right).
~~~

The bars give distance to the nearest integer. Write $\mathbb E_{m,b}$ for expectation with probability proportional to the displayed weights. Put $g_m(b)=F_{m+1}(b)-F_m(b)$ and $`A_m=\{\sum_{i<m}a_i x^i:a_i\in\{0,1\}\}`$.

## A consequence at the same prime and multiplier

Take $j\to\infty$, $n\ge j^2$ and suppose $u=g_j(1)\to0$. All bounds below are uniform along such sequences. There is a nontorsion algebraic unit of degree $d\le j$ reducing to $x$, with $H$ its log Mahler measure, such that

~~~math
   \boxed{\displaystyle
            H\le u+O\left(\sqrt u\,e^{-1/(4u)}\right).}                \tag{1}
~~~

Through the entire $n$-bit width the binary equality partition agrees with the partition at this unit. In particular

~~~math
       H-O(\sqrt H\,e^{-\pi^2/(8H)})\le
              \frac{\ln|A_n|}{n}\le H+\frac{d\ln(3n)}n .             \tag{2}
~~~

There is a stronger prediction about the individual phases inside the long word. Set $m=\lfloor n/3\rfloor$. For every $m\le i<n-m$,

~~~math
 \boxed{\displaystyle
     \mathbb E_{n,1} T_i
       \ll \frac{e^{-1/(4u)}}{\sqrt u}
                        +\frac{j\ln n}{n u}.}                       \tag{3}
~~~

The same bound holds for $\mathbb E_{n,1} S_n/n$. At the short prefix $u\le\mathbb E_{j,1}T_j\le 2u$. In (3) we may take $n\ge 2^j$ and drop the second term. This choice of $j$ relative to $n$ still suffices for the [equivalence to uniform ordinary binary growth](the-optimal-rate-from-one-new-power-on-an-arbitrarily-short-prefix.md#a-fixed-weight-and-an-exact-limit).

Thus one sufficient target is to find any fixed $0<c<1/4$ and $\eta>0$ such that on all sufficiently large eligible inputs with $n\ge2^j$ and $u\le\eta$, **some** middle position has $\mathbb E_{n,1} T_i\ge e^{-c/u}$. This lower bound remains open. Failure of the original conjecture would force the simultaneous upper bounds (3).

## Returning to the integral at the algebraic unit

Use the [local inverse bound (10)](a-degree-j-certificate-from-one-phase-ratio-with-exponentially-small-error.md#a-local-inverse-bound-at-weight-one) to get a unit $\alpha$ of degree $d\le j$ and $H=O(u+2^{-j/16})=o(1)$. We also have

~~~math
             H\gg\left(\frac{\ln\ln j}{\ln j}\right)^3
~~~

by the [degree estimate used in (3)](the-optimal-rate-from-one-new-power-on-an-arbitrarily-short-prefix.md#keeping-the-weight-fixed). Thus $j^{-1}$ is negligible compared with any fixed power of $H$.

Write $F_s^\alpha(b)$ for the negative logarithm of the integral of $`\exp(-b\sum_{i<s}\|v_i^{\mathsf T}y\|)`$ on the character torus of $\mathbb Z[\alpha]$, with $v_i$ the power-basis columns of $\alpha^i$. This is the negative log return probability for the [integer digit law](the-optimal-rate-from-one-new-power-on-an-arbitrarily-short-prefix.md#a-ball-estimate-from-individual-digit-probabilities) by Fourier expansion. Its increments in $s$ decrease by the [algebraic limiting argument](a-degree-j-certificate-from-one-phase-ratio-with-exponentially-small-error.md#removing-the-finite-starting-cost).

For $b>0$ the elementary comparison $`\|t\|\ge 2\|t\|^2`$ and the [truncated Gaussian bound (1)](a-truncated-gaussian-bound-for-each-new-phase-and-ordinary-binary-atoms.md#a-bound-for-every-ordering-of-an-integer-list) give

~~~math
                F_s^\alpha(b)\ge s\,\Phi_{2b}(H).
~~~

Here we use the comparison on the whole integral. For an individual increment let a later width tend to infinity in the forward secant, obtaining

~~~math
           F_{s+1}^\alpha(b)-F_s^\alpha(b)\ge\Phi_{2b}(H).             \tag{4}
~~~

For $1/2\le b\le1$ and small $H$, the [explicit truncation error (3)](a-truncated-gaussian-bound-for-each-new-phase-and-ordinary-binary-atoms.md#how-much-the-truncation-costs) gives

~~~math
              0\le H-\Phi_{2b}(H)
                          \ll \sqrt H\, e^{-b/(4H)} .                \tag{5}
~~~

By [conditional transfer (6)](a-degree-j-certificate-from-one-phase-ratio-with-exponentially-small-error.md#transfer-to-one-polynomial) at weight one, $u\ge H-O(\sqrt H e^{-1/(4H)})-2^{1-j/16}$. The degree bound makes the last error smaller than the first. If $u<H$, then $1/u-1/H=o(1)$ by this inequality, so the same error estimate holds with $u$ inside the error. This proves (1).

## The full length still has the same equalities

For an integer polynomial $D$ of degree below $n$ with $D(\alpha)\ne0$,

~~~math
            \ln|\mathop{\rm Norm} D(\alpha)|
                 \le d\ln\|D\|_1+(n-1)H,                             \tag{6}
~~~

by multiplying the embedding bounds. At coefficient bound one this is $o(n)$ since $d\le\sqrt n$, so the nonzero norm cannot be divisible by $p$. The converse implication is monic division. This proves the partition statement. Apply the [ordinary collision estimate (4) and following bound](a-truncated-gaussian-bound-for-each-new-phase-and-ordinary-binary-atoms.md#ordinary-powers-and-their-largest-fiber) for the lower bound in (2). The upper bound is the [norm packing estimate (8)](one-coefficient-of-the-cayley-distance-polynomial-at-linear-radius.md#the-exact-limiting-exponent).

For the exponential integrals we claim, uniformly at $s\le n$ and $1/2\le b\le1$,

~~~math
       0\le F_s^\alpha(b)-F_s(b)\ll n\,2^{-n/(4d)} .                 \tag{7}
~~~

Indeed the cutoff $R=\lfloor2^{n/(4d)}\rfloor$ still gives $d\ln(nR)+(n-1)H\lt\ln p$ for large inputs in (6). Thus returns with digits bounded by $R$ agree. Every algebraic return is a modular return, and the conditional tail argument giving (6) of the transfer note applies uniformly. The zero digit has probability bounded below, the tail above $R$ is $O(1/R)$, and deleting any digit leaves the distribution maximized at zero. Hence at most a fraction $O(n/R)$ of modular returns have a digit exceeding the cutoff in magnitude. Taking logarithms proves (7).

## Comparing the two weights

At the upper weight $b=1$ and $s=m$ or $n$ we have

~~~math
                       F_s(1)\le sH+O(d\ln n).
~~~

Indeed at least half the integer digit probability uses coefficients of magnitude at most $n^2$, by the inverse-square digit bound. The corresponding readings at the unit number at most $e^{sH}(3n^3)^d$ by norm packing. The maximum modular mass occurs at zero.

The function $b\mapsto F_s(b)$ is concave with derivative $\mathbb E_{s,b}S_s$, by differentiation. Take $b=1-u$ and use (5) and (7). For $s=m,n$,

~~~math
 \begin{aligned}
       \frac1s\mathbb E_{s,1}S_s
         &\le\frac{F_s(1)-F_s(1-u)}{s u}
         \\ &\ll \frac{\sqrt H\,e^{-(1-u)/(4H)}}{u}
                                   +\frac{d\ln n}{su}.
 \end{aligned}
~~~

By (1) the first term is $O(e^{-1/(4u)}/\sqrt u)$. This follows by monotonicity in $H$ and $1/(u+O(\sqrt u e^{-1/(4u)}))=1/u+o(1)$.

Choose a position in $[0,m)$ with expected cost no more than the average for that interval. Translate the interval to put this position at any given $i$ in the middle third. Translation of the window preserves the one-site law since the residue is dilated by a power of $x$. Adding the remaining sites only decreases the expected cost by [nonnegative covariance of two absolute phase costs](the-optimal-rate-from-one-new-power-on-an-arbitrarily-short-prefix.md#diminishing-increments-on-the-prime-cycle), applied to the derivative in each added weight. This proves (3). For $n\ge2^j$, $1/u=O((\ln j/\ln\ln j)^3)$ by (1) and the degree bound, so the second term is absorbed.

There is also a tail estimate for the total cost. Using the two weights to evaluate $\mathbb E_{n,1}\exp(u S_n)$ and applying the exponential Markov inequality gives an absolute $C$ with

~~~math
 \Pr_{n,1}\left\{
     S_n>C\left(n\,u^{-1/2}e^{-1/(4u)}+d\ln(n)/u\right)+t/u
                  \right\}\le e^{-t}\qquad(t>0).
~~~

The proof uses the same prime throughout the transfer to the full width.
