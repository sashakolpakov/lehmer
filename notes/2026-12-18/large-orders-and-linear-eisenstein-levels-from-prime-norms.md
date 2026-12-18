# Large orders and linear Eisenstein levels from prime norms

Put $n=\lceil\log_2 p\rceil$. Write $Y_j(x)$ for the number of distinct subset sums of $1,x,\ldots,x^{j-1}$ in $\mathbb F_p$. For an odd prime $q$, let $J_q(x)$ be the first power of $q$ at which $Y_j(x)$ is odd. This is the least level of a weight-two Eisenstein form matching the $q$-power coefficients of the Lambert series for even support sizes. The level can be bounded on a family of multipliers obtained from prime coefficients of the sum-of-two-squares theta series. [Parity and the exact Eisenstein level](../2026-12-16/the-least-modular-level-detected-by-the-parity-of-ordinary-binary-supports.md#the-exact-section-from-the-support-counts)

Let $X=2^{n-1}$, so $X<p<2X$ for odd primes. Fix $0<\delta<1$ and $A>2/\delta$. Use the primes $U/2<\ell\le U$ congruent to one modulo eight, for $U=(\ln X)^A$. Each supplies one multiplier $x_\ell$ at each sufficiently large prime $p$. On a set of primes of relative density one the following hold together.

* Every $x_\ell$ satisfies $Y_n(x_\ell)>p/n^{A+3}$ and reaches full support by $C_A n$ sites. Consequently $J_q(x_\ell)<qC_A n$ for every odd prime $q$.
* A proportion $1-o(1)$ of the $x_\ell$ have order above $p^{1-\delta}$ and reach full support by $(6+o(1))n$. Thus their three-power Eisenstein level is below $(18+o(1))n$.

There are $\sim U/(8\ln U)$ distinct entries. With larger prime norms one gets orders $p^{1-o(1)}$ and an absolute positive exponential subset-sum rate for almost every entry at **every** sufficiently large prime. On density-one primes every member of this larger catalogue satisfies $Y_n(x_\ell)\ge p^{1-o(1)}$.

## Prime norms and products that stay distinct

For $q_0=e^{2\pi i z}$, the prime coefficient of the weight-one form $\sum_{a,b\in\mathbb Z}q_0^{a^2+b^2}$ is eight at each $\ell\equiv1\pmod4$. At $p\equiv1\pmod4$ choose $D=-1$ and take one $\pi_\ell=a+b\sqrt D$ from each chosen representation $a^2+b^2=\ell$. Use the same list of prime indices at the other primes by choosing $D$ from $-2,2$ such that $D$ is a square modulo $p$. A choice exists because the product of the three quadratic characters at $p$ is one. In any chosen field $K=\mathbb Q(\sqrt D)$, every $\ell\equiv1\pmod8$ splits by quadratic reciprocity. The prime number theorem in the progression $1\bmod8$ gives the asserted list size. The Gaussian theta series supplies the indices and, in the Gaussian case, the representations themselves. [Zagier, the weight-one theta series and its coefficients](https://www.its.caltech.edu/~matilde/Zagier123ModularForms.pdf#page=26)

In all three fields the ring of integers is $\mathbb Z[\sqrt D]$ and the absolute norm is Euclidean. Indeed rounding both rational coordinates of a quotient to nearest integers leaves absolute norm at most $3/4$. Choose once and for all a generator $\pi_\ell$ of one of the two primes above each $\ell$ in each field. Its absolute norm is $\ell$. In the real field balance its embeddings by multiplying by a power of the unit $1+\sqrt2$. In all cases there is an absolute $C\ge2$ such that both embeddings of $\pi_\ell$ have modulus at most $C\sqrt\ell$. Choose either square root of $D$ in $\mathbb F_p$ and reduce
~~~math
                         x_\ell=\pi_\ell/\bar\pi_\ell .
~~~
Here the denominator is nonzero whenever $\ell<p$. This lift has opposite nonzero valuations at the two primes over $\ell$, so neither it nor its conjugate is an algebraic unit. Its two conjugates are exactly the roots of the integer polynomial
~~~math
 W_\ell(Z)=N(\pi_\ell)(Z^2+1)-(\pi_\ell^2+\bar\pi_\ell^2)Z.
~~~
Its coefficient one-norm is $O(\ell)$.

Fix an absolute $C_0$ large enough that $C_0>16C^2$. If $k\ge1$ and $(C_0 U)^k\le X$, then products of the $x_\ell$ over distinct $k$-element subsets are distinct. Indeed write the unreduced products of the corresponding $\pi_\ell$ as $z=a+b\sqrt D$, $z'=a'+b'\sqrt D$. Equality after reduction implies $p\mid ab'-a'b$ since $p\nmid2D$. The bounds on both embeddings give $|ab'-a'b|\le 2C^{2k}U^k<p$. Therefore $z/z'$ is rational. A rational number has equal valuations at the two primes over each $\ell$, which distinguishes the chosen subset. The same determinant argument gives distinctness for each smaller size, including singletons.

A subgroup of order $d$ containing $s$ entries consequently satisfies $\binom{s}{k}\le d$. Since $\binom{s}{k}\ge(s/k)^k$ for $s\ge k$, the number of entries of order at most $p^{1-\delta}$ is at most
~~~math
                    k\,\tau(p-1)\,p^{(1-\delta)/k}.                     \tag{1}
~~~
Here $\tau$ counts positive divisors and there is only one subgroup of each divisor order.

## Bounds at every prime

For any fixed $k\ge2$ take $U=X^{1/k}/C_0$. For a proportion $1-o(1)$ of the entries at every sufficiently large $p$,
~~~math
       \mathop{\mathrm{ord}}_p(x_\ell)>p^{1-(\ln\ln X)^{-1/3}},\qquad
       Y_n(x_\ell)>p^{1/k}/n^3 .
~~~
Indeed $\ln\tau(p-1)\ll\ln p/\ln\ln p$ by the divisor bound, so (1) is $o(U/\ln U)$. For independent uniform binary words of length $n$ let $c(x)$ be their collision probability. Identical words have probability $2^{-n}$. Each nonidentical pair yields a nonzero difference polynomial of degree below $n$ with at most $n-1$ roots in the field. Thus $\sum_{x\ne0}c(x)\le n$ and $1/Y_n(x)\le c(x)$. At most $p^{1/k}/n^2$ entries can fail the support bound. [Maximal order of the divisor function](https://www.ford126.web.illinois.edu/wwwpapers/ddn.pdf#page=1)

There is also a subpower choice $k=\lfloor(\ln\ln X)^{1/3}\rfloor$, $U=X^{1/k}/C_0$. The same order assertion holds, since $(\ln\ln X)^{-1/3}/k\gg(\ln\ln X)^{-2/3}$. The root count gives $Y_n>p^{1/k}/n^3$ for almost every entry as before. In fact $Y_n>e^{c n}$ for almost every entry with an absolute $c>0$. Apply the all-multiplier census at one fixed sufficiently small positive rate. It gives at most $\exp(O(n/\ln n))$ exceptions of order at least $n$, and there are at most $n^2$ elements of smaller order. The logarithm of the catalogue size is asymptotic to $\ln X/k$, which dominates $n/\ln n$. [Every-prime census of small ordinary supports](../2026-12-17/how-many-multipliers-at-one-prime-have-a-small-ordinary-subset-sumset.md#applying-the-census-at-a-single-prime)

For the polylogarithmic catalogue $U=(\ln X)^A$ instead put $k=\lfloor\ln X/\ln(C_0U)\rfloor$. For any fixed $\eta>0$, density-one primes satisfy $\tau(p-1)\le(\ln X)^{1+\eta}$. To verify this, sum over divisors $d\le\sqrt{2X}$, pairing each with its complementary divisor. Brun–Titchmarsh bounds the sum of $\tau(p-1)$ over the primes of the dyad by $O((X/\ln X)\sum_{d\le\sqrt{2X}}1/\varphi(d))=O(X)$. The reciprocal totient sum is $O(\ln X)$ by expanding $d/\varphi(d)=\sum_{m\mid d}\mu^2(m)/\varphi(m)$ and using $\sum_m\mu^2(m)/(m\varphi(m))<\infty$. Markov's inequality proves the claim. Formula (1) is then at most $(\ln X)^{2+\eta+A(1-\delta)+o(1)}$, which is $o(U/\ln U)$ for $0<\eta<A\delta-2$. [Brun–Titchmarsh inequality](https://ford126.web.illinois.edu/sieve2023.pdf#page=22)

## Original-width support and the least Eisenstein level

At all three height scales include all three fields. There are $O(U/\ln U)$ polynomials of degree two, each with $`\ln M(W_\ell)\le\ln\|W_\ell\|_1\ll\ln U`$. Take primitive parts when necessary. The resultant collision estimate gives, for each polynomial, $O(T\ln U)$ primes in the dyad where some root has $Y_n\le T$, for $2\le T\le X$. This estimate counts distinct binary words with the same reading, using the fact that every signed binary difference trimmed of its initial power is monic up to sign and has unit constant. [Resultant incidence estimate, (3)](near-full-binary-subset-sums-from-a-product-of-power-traces.md#counting-the-primes-at-the-original-width)

Taking $T=2X/(U n^2)$ costs $O(X/n^2)$ exceptional primes for the whole catalogue. This gives $Y_n>p/n^{A+3}$ at polylogarithmic height and $Y_n\ge p^{1-o(1)}$ at subpower height for every entry, on density-one primes. For fixed $k\ge2$ the same choice gives $Y_n\gg_k p^{1-1/k}/n^2$ for every entry on density-one primes. One can also average before discarding the exceptional entries. The mean bad fraction over primes is $O(Tn\ln U/X)$. At polylogarithmic height choose $T=2X/n^{1+1/10}$, and at subpower height choose $T=2X/n^2$. At fixed $k\ge2$ choose $T=2X/n^{2+1/10}$. In all cases the mean tends to zero. Two applications of Markov's inequality, or the square root of the mean as a cutoff, show that on density-one primes a proportion $1-o(1)$ of entries have respectively $p/Y_n<n^{1+1/10}$, $p/Y_n<n^2$ and $p/Y_n<n^{2+1/10}$ in these three regimes.

Here full support follows from a short list of disjoint windows. Fix $m$ and let $h=\lceil n/\ln n\rceil$. Independently choose exponents $e_i$ from the $h$ consecutive integers beginning at $in+(i-1)h$ for $1\le i\le m$. Outside $X^{o(1)}$ primes the $h^m$ values $s=\sum_i x^{e_i}$ are distinct and nonzero at **every** catalogue entry in the polylogarithmic and subpower ranges. For fixed $k\ge2$ the same holds outside $X^{1/k+o(1)}$ primes. Each equality or zero gives, after trimming and normalizing, a nonzero monic polynomial with unit constant, at most $2m$ sites and degree $O_m(n)$. Distinct exponent tuples give distinct formal polynomials by the disjoint windows. None of these polynomials shares a root with $W_\ell$ in characteristic zero. Their nonzero resultants have log absolute value $O_m(n\ln U+\ln n)$ by evaluation at the two roots of $W_\ell$. The number of pairs of exponent choices is $O_m(n^{2m})$, and the catalogue size is $O(U/\ln U)$. The product thus has at most $U X^{o(1)}$ distinct prime factors in the dyad.

Write $A_x$ for the width-$`n`$ support and $\Delta=p/|A_x|-1$. If $h^m>\Delta^3$, the support is full by $(m+2)n+mh$. Indeed the nontrivial Fourier energy of the uniform measure $\mu$ on $A_x$, using $\widehat\mu(0)=1$, is $\Delta$. Averaging over the distinct nonzero $s$ gives some $s$ for which $\sum_{\xi\ne0}|\widehat\mu(\xi)\widehat\mu(s\xi)|^2\le\Delta^2/h^m$. Cauchy–Schwarz and Parseval then give $p/|A_x+sA_x|-1\le\Delta^2/h^m$. If $\Delta>0$ the strict hypothesis gives $|A_x+sA_x|+|A_x|>p$. Adding $x^{(m+1)n+mh}A_x$ covers the field. The copies of a word used in $sA_x$ occupy disjoint blocks between the first and the final word. The case $\Delta=0$ already has full support. [Disjoint-window amplification](../2026-12-16/the-least-modular-level-detected-by-the-parity-of-ordinary-binary-supports.md#a-linear-upper-bound-for-almost-all-multipliers-at-each-prime)

At polylogarithmic height take any fixed integer $m>3(A+3)$ for the entire catalogue and take $m=4$ for the proportion tending to one. At both subpower and fixed-$`k`$ heights $m=7$ suffices for the proportion tending to one, giving full support by $(9+o(1))n$ there. Once full, the support retains the odd cardinality $p$ at every later width. Taking a power of $q$ at least the first full width proves the level assertions. The unrestricted question still asks for control of an arbitrary eligible multiplier, which need not have a representation by one of these prime norms.
