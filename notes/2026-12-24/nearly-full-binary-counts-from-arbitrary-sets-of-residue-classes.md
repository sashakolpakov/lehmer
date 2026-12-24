# Nearly full binary counts from arbitrary sets of residue classes

## A statement about one finite cyclic group

Let $p$ be an odd prime of bit length $n$, $x$ of order at least $n$ modulo $p$, and $`B_i`$ independent fair bits. Put

~~~math
 X_J=\sum_{i\in J} B_i x^i\bmod p,\qquad
 S_J=\ln|\mathop{\rm supp} X_J|,\qquad
 S=S_{[0,n)},\qquad s=S/n .
~~~

All intervals of positions are integral. Suppose the minimum rate $s$ tends to zero along some sequence with $n\to\infty$, minimizing over primes of bit length $n$ and eligible $x$. Use the [retained bands of widths](linear-masks-throughout-almost-every-dyadic-band.md#statement-at-the-original-bit-length) under that hypothesis. In particular the excluded indices $j$ of bands $`2^j\le n<2^{j+1}`$ have finite sum of $1/j$.

**Theorem.** On the retained bands take **any** minimizing pair. Fix $`0<\epsilon<1`$. Take any integers $q\to\infty$ with

~~~math
   \gcd(q,2\varphi(\mathop{\rm rad}q))=1,\qquad
                  qs=o\big(\ln q\sqrt{\ln\ln q}\big).                 \tag{1}
~~~

Here $\mathop{\rm rad}q$ is the product of the distinct prime divisors. In particular every odd prime power meets the arithmetic condition. Select **any** $m$ classes modulo $q$ where

~~~math
                q\exp(-(\ln q)^{1-\epsilon})\le m\le q.              \tag{2}
~~~

Let $I$ consist of all their positions in $[0,n)$. Then, uniformly in $J\subseteq I$,

~~~math
       \boxed{\displaystyle
         -\ln\max_y\Pr(X_J=y)
                \ge (1-o(1))\frac{qs}m |J|.}                         \tag{3}
~~~

Consequently

~~~math
     \boxed{\displaystyle
      -\ln\max_y\Pr(X_I=y)\sim S_I\sim S.}                            \tag{4}
~~~

For example one can take every odd prime $q\to\infty$ up to

~~~math
               s^{-1}\ln(1/s)(\ln\ln(1/s))^{1/3}
~~~

and $m=\lceil q\exp(-\sqrt{\ln q})\rceil$. Indeed $q/(\ln q\sqrt{\ln\ln q})$ is eventually increasing, so the upper endpoint suffices to check the growth condition. The fraction of positions retained tends to zero. The conclusion holds even if the classes are chosen after seeing the multiplier. All Rényi entropies of nonnegative order, including Shannon entropy, lie between the two quantities in (4).

## The lattice estimate at every algebraic unit

Let $\alpha$ be any nontorsion algebraic unit, $q\to\infty$ any integers, $b=\ln M(\alpha^q)$ and

~~~math
                 L=\ln q,\qquad L_* = L\sqrt{\ln L}.
~~~

For any $`0<B\le b`$ with $`B=o(L_*)`$, take $m$ as in (2) and any finite set of integer sites $J$ in $m$ classes modulo $q$. Every nonzero lattice $\Lambda$ of integer relations on $`(\alpha^i)_{i\in J}`$ satisfies

~~~math
   \boxed{\displaystyle
        \frac{\ln\det\Lambda}{\mathop{\rm rank}\Lambda}
        \ \ge\ \frac Bm\left(1-C_\epsilon\sqrt{\frac B{L_*}}\right).}  \tag{5}
~~~

The determinant means Euclidean covolume in the span. There is no degree or length restriction. There is also a uniform lower bound $`c_\epsilon\min(b,L_*)/m`$ for arbitrary $b$.

Here are the details. Suppose the ratio is below $u=(1-\delta)B/m$ with $`0<\delta<1`$, $`B\le L_*`$. By the [polynomial module and projection estimate (7)](arbitrary-rows-at-every-large-integer-stride.md#a-lattice-estimate-with-all-divisors-available) there is a set of $t\le m$ of the labels and a column space $W$ over $\mathbb Q(T)$ of dimension $d$ on them such that

~~~math
     (\alpha^i)_i\in W(\alpha^q),\qquad
       1\le d\lt t,\qquad d\ln(1/(2u))\le2h(W)\le2u(t-d).              \tag{6}
~~~

Indeed the [proof of the lattice implication](a-square-root-bound-on-arbitrary-rows-at-a-large-stride.md#a-lattice-bound-at-a-unit) uses only $`mu<b`$ to preserve rank on specialization. It produces an admissible row space. Take its bilinear annihilator, of the same height by complementary minors. The extra size conditions in those notes are used after (6).

As $\ln(1/(2u))\ge(1-o(1))L$, we have

~~~math
                d\le 3B/L,\qquad t\ge mL/(3B).
~~~

In particular $B\ge L/3$ is necessary. Apply the [height estimate (1)](the-height-of-a-space-containing-many-powers-at-one-specialization.md#a-bound-independent-of-the-degree-in-the-parameter) with $h(W)\le(1-\delta)B$. It gives

~~~math
     L\le \exp\left(\frac{9CB^2}{\delta^4 L^2}\right)
             \big(\ln(2q/m)+\ln(3B/L)\big)\ln(2+B).
~~~

By (2) the product after the exponential is at most $L^{1-\epsilon/2}$ eventually. Taking logarithms yields $`\delta\le (18C/\epsilon)^{1/4}\sqrt{B/L_*}`$. Using a larger constant proves (5). The same proof works with $`B\le c L_*`$ for sufficiently small fixed $c=c(\epsilon)$, so replacing $B$ by $`\min(b,cL_*)`$ gives the last assertion.

Apply the [absolute Fourier estimate (4)](../2026-12-18/sharp-peak-bounds-on-arbitrary-masks-and-the-width-before-saturation.md#a-low-threshold-for-arbitrary-lists) to the list at the unit. At a price equal to the right side of (5), every lattice costs at least as much as the zero lattice. The price is $o(1)$, so

~~~math
        -\ln\max_z\Pr\left(\sum_{i\in J} B_i\alpha^i=z\right)
                         \ge(1-o(1))\frac Bm |J| .                   \tag{7}
~~~

For $B=b$ and $\mathbb Q(\alpha^q)=\mathbb Q(\alpha)$ the coefficient of $`|J|`$ is asymptotically sharp. At fixed $\alpha,q$ take $N$ whole periods and let $N\to\infty$. In each embedding the sum has modulus at most $`C_{\alpha,q} N\max(1,|\sigma(\alpha^q)|^N)`$. The ring of integers is a lattice in the real and complex embedding coordinates, so covering these boxes by translates of a bounded fundamental domain gives at most $`\exp(Nb+O_{\alpha,q}(\ln(2N)))`$ values, counting each complex pair with two real dimensions. Divide by $mN$ on the logarithmic scale, then let $q\to\infty$ under the stated hypotheses.

## Returning to the prime

The [retained band estimates (3)–(5)](linear-masks-throughout-almost-every-dyadic-band.md#choosing-the-exceptional-bands) give a minimizing algebraic unit $\alpha$ of degree $f$ with

~~~math
      H=\ln M(\alpha)\sim s,\qquad f\ln(4n)=o(ns),
                    \qquad s\gg(\ln n)^{-3}.
~~~

All binary partitions at the prime and unit agree through width $2n$, so this applies to the individual probabilities on every mask by setting other digits to zero. In particular (1) implies $q=o(n)$, since for large $q$ one has $`\ln q\sqrt{\ln\ln q}<\sqrt q`$, so $q\le s^{-2}$ eventually.

By the [exponent gcd and degree argument (7)](a-lower-bound-for-random-deletions-from-two-binary-counts.md#the-upper-bound-on-the-number-deleted),

~~~math
   e_q=[\mathbb Q(\alpha):\mathbb Q(\alpha^q)]
        \mid\gcd(q,2\varphi(\mathop{\rm rad}q)),\qquad
                         b=qH/e_q .
~~~

For clarity, the two facts used there are that the minimizing polynomial has exponent gcd one by strict concatenation and that every nontorsion unit of degree at most $f$ has log measure greater than $H/2$, by the embedding bound and $f\ln(4n)=o(ns)$. Thus the [divisor formula (5)](../2026-12-18/a-divisor-list-for-all-powers-of-small-log-measure.md#when-the-original-log-measure-is-less-than-twice-the-minimum) applies. Condition (1) gives $`e_q=1`$ and $b\sim qs$. Use (7) with $B=b$ to prove (3). Since $`|I|=mn/q+O(m)`$ and $`S_I\le S`$, this proves (4).

Without the coprimality condition the same argument gives (3) divided by $`e_q`$ whenever $`qs/e_q=o(L_*)`$. In particular for powers of two the loss factor is at most two. The count in (4) is relative to $S$. It still allows $S/n$ to approach zero.
