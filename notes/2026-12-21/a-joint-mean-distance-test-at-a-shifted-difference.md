# A joint mean distance test at a shifted difference

## A finite inequality

For an $n$-bit prime $p$ take $x$ of order at least $n$ modulo $p$. Write $|y|_p$ for the least absolute residue in magnitude. Set

~~~math
 \mathcal C=\left\{u:16\sum_{i=0}^{n-1}|ux^i|_p\le 3np\right\},
 \qquad C=|\mathcal C|,\qquad B=\ln(p/C),\qquad b=B/n .
~~~

For $k\ge2$ an integer put $\ell=\lceil n/k\rceil$ and

~~~math
        D_k=\#\{u:u\in\mathcal C,\ (1-x^\ell)u\in\mathcal C\}.
~~~

The case $k=2$ compares a word with its differences at half the length. To state the unconditional estimate use the [two prefix counts](a-short-prefix-and-the-mean-distance-in-a-prime-cycle.md#reading-the-degree-from-a-second-precision) with $m=\lceil n/4\rceil$, $Q=2^{\lceil n^{2/3}\rceil}$,

~~~math
 V_j=\#\{u:Q^j|ux^i|_p\le p\ (0\le i\lt m)\},\qquad A=\ln(p/V_1),\qquad a=A/n .
~~~

There are absolute $c,\delta>0$ such that for sufficiently large $n$,

~~~math
 \boxed{\quad a\le\delta,\quad \ln(V_1/V_2)\le A/2
 \quad\Longrightarrow\quad
 \frac32 B+c\,\frac{B^2}{n}\ \le\ \ln(p/D_2)\ \le\ \frac32 A .\quad} \tag{1}
~~~

The upper bound on the cost is important. In this range a fixed proportional gain above $3B/2$ would give a fixed proportional gap between $B$ and $A$. In fact the following statement involving **only the one set** $\mathcal C$ is equivalent to uniform exponential growth of binary subset sums of $1,x,\ldots,x^{n-1}$.

> There exist $\eta,\delta'>0$ such that for every sufficiently large $n$, every $n$-bit prime and every $x$ of order at least $n$, the condition $B\le\delta' n$ implies
>
> $D_2/p\le (C/p)^{3/2+\eta}$.

Call this assertion (2). For sufficiency one may restrict (2) to order greater than $p^{1/3}$ and impose both prefix conditions of (1) for any fixed positive cutoff on $a$. The result proved here gains $cb$ in the exponent in the prefix range. It leaves the absolute $\eta$ open.

## Parameters and independent pieces

Work along any sequence with $n\to\infty$, $a\to0$ and $\ln(V_1/V_2)\le A/2$. This proves a uniform implication once the constants in the gain are absolute, by taking a diagonal sequence if necessary. Write $s=1/4$ and $`\phi(y)=1-4\|y\|`$ in turns. Use the nontorsion algebraic unit $\theta$ reducing to $x$ from [the prefix estimate](a-short-prefix-and-the-mean-distance-in-a-prime-cycle.md#why-the-prefix-gives-enough-precision). With $d$ its degree, $H$ its log Mahler measure, $L=d\ln(2n)$, $P=P_\phi$ the pressure of $\phi$ and $I=I_\phi$ its rate at $s$, equations (4), (5), (7) and (8) there give

~~~math
 \begin{aligned}
 A &= mH+d\ln Q+O(L), &\quad \ln(V_1/V_2)&=d\ln Q+O(L),
 \\ B &= nI+O(L), & I&\sim sH,\qquad d\ll an^{1/3}.
 \end{aligned}                                                       \tag{3}
~~~

Thus $H\asymp a\gg n^{-1/3}$, since $A\ge\ln Q-O(1)$ and $L=o(A)$. In particular $L=o(nH^2)$. Take a maximizer $z$ of $sz-P(z)$. We have

~~~math
           z\sim H,\qquad P(z)=o(H).
~~~

Indeed $I\sim sH$ and $P(z)\ge\max(0,z-H)$ bound $z$ from both sides.

Write $X$ for a Haar character of $\mathbb Z[\theta]$ in turns and $S_r(X)=\sum_{i<r}\phi(X(\theta^i))$ starting at $i=0$. The Fourier expansion has weights $a_j=8/(\pi^2j^2)$ on odd cosines. Positivity and superadditivity give $\ln\mathbb E e^{zS_r(X)}\le rP(z)$. Put $G=\lceil 20L/H\rceil$. By [the coupling at one prime](a-single-prime-error-for-band-persistence-and-the-return-index.md#coupling-with-a-bounded-total-error), over at most $2n$ positions one can exchange a uniform prime word with a concatenation of $q$ independent Haar words at total error $O(qG)$ in distance in turns. The dependence is linear since each successive join of two pieces costs $O(G)$, the triangle inequality sums these errors and grid rounding costs $O(1)$. This also bounds the error for the sum of $\phi$ on differences at a given shift, since each position enters at most twice.

## The loss from averaging translates

For fixed characters $T_0,\ldots,T_{k-1}$ put
$R_i=k^{-1}\sum_{j<k} e^{2\pi\mathrm i T_j(\theta^i)}$. For $0\le z\le1$,

~~~math
 \ln\mathbb E_X \exp\left(\frac zk\sum_{j\lt k} S_\ell(X-T_j)\right)
 \le \ell P(z)-c_0z^2\sum_{i<\ell}(1-|R_i|^2)                       \tag{4}
~~~

with absolute $c_0>0$. First truncate the odd Fourier series. At every site and harmonic combine the phases into a single cosine. Removing its phase can only increase the integral by the triangle inequality on the exponential series in characters. Increasing the amplitudes to $za_j$ at all higher harmonics also increases the integral. The first harmonic at site $i$ has amplitude $za_1|R_i|$.

For completeness, under a tilt by a nonnegative linear combination of cosines of characters, any two such cosines have nonnegative covariance. Write the covariance with two independent copies using half the product of differences. In the unnormalized integral substitute $X=U+V$, $X'=U-V$, which preserves product Haar by surjectivity on the torus. Each difference becomes a product of two sines times $-2$, and the two tilt exponents together give a sum of terms $2t\cos(\alpha(U))\cos(\alpha(V))$ with $t\ge0$, writing the angles in radians. Taylor expansion therefore gives a sum of squares with nonnegative coefficients.

Consequently while raising any first amplitude from $u$ to $v$, the derivative of the log integral is at least that with only this cosine present. The latter integral is $`J(t)=\int_0^1 e^{t\cos(2\pi y)}\,dy`$, since the character is nontrivial. On $[0,1]$, $J'(t)\ge t/2$ by the series and $J(t)\le e$. Restoring this amplitude gains at least $(v^2-u^2)/(4e)$ in the log integral. Restore all of them and let the truncation grow, using absolute convergence. This proves (4).

## Conditioning on the differences

We allow $2\le k$ with $k^2L\le c_1 nH^2$ for a sufficiently small absolute $c_1$. In particular $k=o(\sqrt n)$ and $(k+1)\ell\le2n$ eventually. We prove

~~~math
       \ln(p/D_k)\ \ge\ (1+1/k)B+c_2 B^2/(kn).                     \tag{5}
~~~

Take $k+1$ independent Haar pieces $X_0,\ldots,X_k$ of length $\ell$. Put $W_j=X_j-X_{j+1}$ for $0\le j<k$. The variables $X_0,W_0,\ldots,W_{k-1}$ are independent Haar by the triangular change of variables. Up to padding fewer than $k$ terms, the two tests imply

~~~math
       \sum_{j\lt k}S_\ell(X_j)\ge sk\ell-O(kG),\qquad
       \sum_{j\lt k}S_\ell(W_j)\ge sk\ell-O(kG).                         \tag{6}
~~~

The second event costs at least $k\ell I-O(kL)$ in negative log probability by exponential Markov at $z$.

First discard the event $\sum_{j<k-1} S_\ell(W_j)>(7/8)(k-1)\ell$. Its probability is at most

~~~math
          \exp\big(-(k-1)\ell(7z/8-P(z))\big).
~~~

This costs at least $(k+1)\ell I+c_3 k\ell H$ for small $H$, since $7(k-1)/8-(k+1)/4\ge k/16$ for $k\ge2$.

Condition now on all the $W_j$ outside this discarded event. Then $X_j=X_0-T_j$ for $T_j=\sum_{h<j}W_h$. At each $i$ the sum of squared chord lengths between successive terms of the average $R_i$ in (4) is at most $4k(1-|R_i|^2)$, by subtracting the common mean and using the squared triangle inequality. Each chord is at least four times the corresponding distance in turns. Thus

~~~math
 \sum_{i<\ell}(1-|R_i|^2)
 \ge \frac4k\sum_{i<\ell,\ j\lt k-1}\|W_j(\theta^i)\|^2
 \gg \ell ,
~~~

since the sum of the distances is at least $(k-1)\ell/32$. By (4) and Markov at $z/k$, the conditional probability of the first event in (6) is at most

~~~math
           \exp\big(-\ell I-c_4\ell H^2+O(L)\big).
~~~

Multiply by the bound for the second event and add back the discarded probability. We obtain

~~~math
         \ln(p/D_k)\ge (k+1)\ell I+c_5\ell H^2-O(kL).
~~~

Using (3) and decreasing $c_1$ to absorb the error proves (5).

## A lower bound on the joint probability

For the same range of $k$ we have

~~~math
         \ln(p/D_k)\le (1+1/k)nsH+O(kL+H\sqrt n).                  \tag{7}
~~~

Split each of $k+1$ pieces into two independent Haar words, the first of length

~~~math
             t=\left\lceil s\ell+K(G+\sqrt n/k+1)\right\rceil
~~~

with a sufficiently large absolute $K$. This is less than $\ell$ eventually since $kG/n=o(1)$. In all the first parts require the initial point to lie in the [embedding box](energy-at-a-prescribed-band-at-every-prime.md#a-translate-of-a-small-box-inside-the-band) of half-widths $1/(100nd\max(1,|\sigma\theta|^{\max(t,d)}))$. This costs at most $(k+1)(tH+O(L))$. On these parts the ordinary and difference readings are all at least $1-O(1/n)$.

On the remaining parts the two sums, each over $k$ pieces, are centered and each has variance at most $k\ell$. Indeed the difference characters across pieces are independent Haar by the same triangular map. Within a piece any two distinct powers are rationally independent because a rational power value $\theta^h\in\mathbb Q$ for $h\ge1$ would be a rational unit, hence $\pm1$. Thus any two distinct readings are independent under Haar. By Chebyshev and a union bound both remainder sums are at least $-4\sqrt n$ with probability bounded below by an absolute constant. These parts are independent of the box conditions.

Rejoin and round. The surplus $k(t-s\ell)$ covers both the error $O(kG)$ and the losses from these remainders and padding. This proves (7). For $k=2$, $L+H\sqrt n=o(d\ln Q)$, so (3) gives the right side of (1). More generally the error in (7) is $o(nH^2/k)$ whenever $k^2L=o(nH^2)$.

## Why the critical exponent is three halves

Assume (2). Along a sequence with $a\to0$ subject to the second prefix condition we have $b\to0$, and (1) gives

~~~math
                (3/2+\eta)B\le 3A/2 .
~~~

This gives precisely the [fixed proportional gain](a-short-prefix-and-the-mean-distance-in-a-prime-cycle.md#why-a-fixed-gain-suffices) needed for uniform growth, even with the indicated restrictions on the test. In particular a failure of uniform growth would force examples with $B\to\infty$, $B=o(n)$ and $\ln(p/D_2)/B\to3/2$, by taking the sequence with $B/A\to1$ there.

Conversely, under uniform growth the [dissociated cosine estimate](counting-narrow-bands-of-exponential-sums-on-several-intervals.md#a-test-using-two-fixed-bands) gives exponential sparsity of starts with real cosine average at least $s/2$. Truncate the positive odd Fourier series of $\phi$ at a fixed cutoff with discarded weight less than $s/2$. Membership in $\mathcal C$ forces such a cosine average for one of these finitely many dilations, each invertible at large $p$. Hence $B\gg n$ uniformly and (2) holds for a sufficiently small $\delta'$.

The lower bound construction also explains the coefficient for each fixed $k$. On sequences with $B/A\to1$ and $a\to0$, equations (3), (5) and (7) force $\ln(p/D_k)/B\to1+1/k$. The excess in (5) is uniform at the smaller scale $B^2/(kn)$.
