# A product of centered residues after periodic deletion

## One signed sum and one rational number

Let $p$ be an odd prime, $`n=\lceil\log_2 p\rceil`$, and $x$ have order at least $n$ modulo $p$. Use the centered representative $`[b]_p`$ in $(-p/2,p/2)$. Choose a prime $m=m(n)$ tending to infinity with $m=o(n)$, for example the first prime above $\sqrt n$. Discard positions divisible by $m$, including zero. Write

~~~math
  I=\{0\le i\lt n:m\nmid i\},\qquad N=|I|,\qquad
  D_L=\left\{\sum_{i\in I} b_i x^i:b_i\in\mathbb Z,\ |b_i|\le L\right\}.
~~~

Allow positive integer $L=L(n)$ with $\ln L=o(n/m)$. Put

~~~math
  T_L(p,x)=
   \min_{\substack{a\ne0,\ z\in D_L\setminus\{0\}}}
                  |[a]_p [az]_p|,
  \qquad
  G_n(L)=\min_{p,x}\frac1N\ln\frac{p}{T_L(p,x)}.
~~~

Thus $`T_L`$ minimizes $`|uv|`$ over nonzero rational numbers $u/v$ reducing to a nonzero member of $`D_L`$. The coefficient $a$ is unrestricted. Denote the version with $a=1$ by $`T_L^{(1)}`$ and its corresponding minimum rate by $`G_n^{(1)}(L)`$.

Let $h$ be the infimum of the positive log Mahler measures of algebraic units, and $`u_0=(\ln 2)/68`$. Then

~~~math
   \boxed{\begin{aligned}
   \lim_{n\to\infty}\min\{u_0,G_n(1)\}&=\min\{u_0,h\},
   \\ \lim_{n\to\infty}G_n(L)&=h \qquad (L\to\infty).
   \end{aligned}}                                                    \tag{1}
~~~

The same formulas hold for $`G_n^{(1)}`$. Both statements remain valid after omitting **any** $o(2^n/n)$ primes at each length. They also hold when $m=2$ is fixed, in which case $I$ consists of the odd positions and $N=\lfloor n/2\rfloor$.

In particular uniform exponential growth of the ordinary binary sums is equivalent to the following assertion for **one** such choice of $m$. For some $\epsilon>0$, at arbitrarily large bit lengths every eligible input admits

~~~math
                    0< |[a]_p[az]_p|\le p^{1-\epsilon},
            \qquad z\in D_1 .                                      \tag{2}
~~~

Indeed uniform growth is equivalent to $h>0$ by the [unit criterion](../2026-12-23/doubling-near-the-smallest-ordinary-binary-count.md#lifting-a-choice-near-the-minimum). A proof of (2) is missing. The periodic deletion rules out **all** nonzero rational values in the construction below. This removes the lower cutoff on the integer in the [earlier test](../2026-12-22/one-rational-slope-below-the-square-root.md#the-first-integer-hit-at-the-original-width) and allows the denominator to be chosen after the positions and signs. The cost in positions can be $o(n)$.

## Lower bounds at every prime

Let $`B_L`$ use the same positions and digits $0,\ldots,L$, so that $`D_L=B_L-B_L`$. The shortest gap between consecutive elements in circular order has length at most $`p/|B_L|`$, giving

~~~math
                   T_L\le T_L^{(1)}\le p/|B_L| .
~~~

For binary digits the [one-in-sixty-eight theorem](../2026-12-19/the-original-binary-count-at-the-one-in-sixty-eight-cutoff.md#a-bound-at-every-prime) gives log count at least $`n\min(u_0,h)`$ before deletion. The deletion loses at most $\lceil n/m\rceil\ln 2=o(n)$ for $m\to\infty$. For $m=2$, apply that theorem directly to the first $N$ powers of $x^2$, whose order is at least $N$, and multiply by $x$.

For $L\to\infty$ the [relation determinant estimate for any selection of positions](../2026-12-19/a-logarithmic-digit-alphabet-for-the-exact-finite-support-bound.md#consequences-at-a-prime) applies with $t=e^h$, since $`h<(\ln2)/3`$ by the [degree-ten example](../2026-12-22/the-sharp-scale-for-products-in-a-fixed-number-field.md#a-fixed-example). The [smaller-alphabet bound (6)](../2026-12-19/a-logarithmic-digit-alphabet-for-the-exact-finite-support-bound.md#the-error-for-smaller-alphabets) gives $`\ln|B_L|\ge Nh-o(N)`$.

## Excluding every rational value before reduction

Fix a nontorsion unit $\theta$ of degree $d$ and log measure $`H<(\ln2)/3`$. Put $K=\mathbb Q(\theta)$. For $m=2$ we can suppose $\theta$ is not a square in $K$. Otherwise replace it by a square root in $K$, which is a unit generating the same field with half the log measure. The process terminates since only finitely many units of degree at most $d$ have log measure bounded by $H$, by the elementary coefficient bounds. For $m\to\infty$ this same finiteness shows that $\theta$ cannot be an $m$-th power in $K$ for large $n$.

Choose $\beta$ with $\beta^m=\theta$. Then $[K(\beta):K]=m$. Indeed, for degree $`e<m`$ the relative norm would give $b\in K$ with $b^m=\theta^e$. Since $m$ is prime, Bézout would make $\theta$ an $m$-th power. Thus a signed value at $\beta$ has the unique form

~~~math
        Z=\sum_{j=1}^{m-1}\beta^j U_j,\qquad
        U_j=\sum_{i\in I,\ i\equiv j\bmod m} b_i\theta^{(i-j)/m}\in K .
~~~

As $1$ is an additional independent basis element, $Z$ cannot equal **any** nonzero rational number.

A column of length $l$ has at most $e^{lH}(1+2lL)^d$ values. Divide each embedding coordinate by $`\max(1,|\sigma\theta|)^l`$. The resulting points lie in the radius $lL$ ball in the maximum norm on the real embedding space (complex coordinates have complex modulus). Distances between distinct points are at least $e^{-lH/d}$ by the nonzero integral norm of the difference. Disjoint balls of half that radius give the count. Hence the number of distinct $Z$ is at most

~~~math
        \exp\left(NH+md\ln(1+2\lceil n/m\rceil L)\right)
                    =\exp(NH+o(n)).                                  \tag{3}
~~~

Fix $`0<\xi<(\ln2)/3`$. There are $O(R\ln(2R))$ integer pairs $(u,v)$ with $`0<|uv|\le R`$ for $R=2^n e^{-N(H+\xi)}$, by summing over $`|v|`$. For each pair and each $Z$, delete the primes dividing the nonzero absolute norm of $v Z-u$ in $K(\beta)$. Its logarithm is $`O_\theta(mdn)`$, since $`|\sigma\beta|^m\le e^H`$, $`|u|,|v|\le 2^n`$ and $\ln L=o(n)$. By (3) the total number of deletions is $2^n\exp(-N\xi+o(n))=o(2^n/n)$.

For fixed $m=2$ the [fixed-field prime count](../2026-12-23/comparing-the-multiplicities-of-two-uniformly-chosen-subsets.md#preserving-the-whole-experiment-at-a-prime) gives a positive proportion of primes admitting a reduction $\beta\mapsto x$. For $m\to\infty$ apply it to $\theta\mapsto y$ instead. The number of primes $p\equiv1\bmod m$ in the dyad is $O(2^n/((m-1)n))=o(2^n/n)$ by [Brun–Titchmarsh](../2026-12-21/the-two-binary-minima-in-the-same-prime-cycle.md#how-many-primes-need-to-be-excluded). At the others there is a unique $x$ with $x^m=y$. In both cases $\beta\mapsto x$ is a reduction because the minimal polynomial is $`P_\theta(T^m)`$, and $x$ has order at least $n$ since $x^m$ does. For the last assertion, any smaller order would give a nonzero norm of $\theta^j-1$ divisible by $p$ for some $`1\le j<n`$, although its modulus is at most $`2^d e^{nH}<p`$ eventually.

At all these surviving primes $`T_L>R`$. Hence $`\limsup G_n(L)\le H+\xi`$. Let $\xi$ decrease to zero and $H$ approach $h$ to conclude (1), including the restricted case by $`T_L^{(1)}\ge T_L`$.

## Several freely chosen signed sums at every multiplier

There is also a quantitative version with **no positional deletions**. Return to

~~~math
 A=\sum_{i\lt n}\{0,x^i\},\qquad S=\ln |A|,\qquad D=A-A .
~~~

Fix $q\ge2$. Define

~~~math
 J_q=\max\left\{(q-1)\ln p-\sum_{i=0}^{q-1}\ln |[az_i]_p|:
       a\ne0,\quad 0\ne z_i\in x^i+2D\right\}.
~~~

Here $2D$ denotes the dilation $`\{2z:z\in D\}`$. The offsets prescribe just the coefficient parities. For all sufficiently large inputs,

~~~math
                       J_q\ge q S-\ln p-O(q).                        \tag{4}
~~~

Outside $`O_q(2^n/n^3)`$ primes, **simultaneously for every eligible $x$**,

~~~math
                         J_q\ll_q S .                                \tag{5}
~~~

In particular a single fixed $q$ with $`J_q\gg n`$ uniformly at arbitrarily late lengths outside any vanishing proportion of primes would give exponential growth. Conversely exponential growth implies this for all sufficiently large fixed $q$ by (4). For the first direction use (5) and the [fixed-unit realization](../2026-12-23/doubling-near-the-smallest-ordinary-binary-count.md#lifting-a-choice-near-the-minimum), since under failure a positive proportion of primes at every sufficiently large length have some eligible input with $S/n$ below any prescribed positive constant.

To prove (4), use the [one-frequency estimate (4)](a-single-frequency-and-a-small-integer-minor.md#the-lower-bound-for-any-subset-of-the-prime-cycle) with base $`B=\lfloor |A|/64\rfloor`$ and one digit. As $`|A|\ge n`$ this base is large enough eventually. Choose $2a$ so that $2aD/p$ hits the arc of radius $\eta=1/(16B)$ about every center simultaneously. Use the centers $2\eta-a x^i/p$ after choosing $a$. This gives $`0<[az_i]_p\le3\eta p\ll p e^{-S}`$ as required.

### A short relation from a product

Write $`y_i=[az_i]_p`$. For any $U\ge0$, whenever

~~~math
                  \prod_i |y_i|\le (p e^{-U})^{q-1},
~~~

there is a nonzero integral vector $c$ with $`\sum_i c_i y_i=0`$. The key point is the size of a list fixed **before** choosing $p,x,a$ or the $`z_i`$. One list of at most $`O_q(n^q 2^n e^{-U})`$ possibilities suffices, with every coefficient $`O_q(2^n)`$.

Indeed round each magnitude up to a power of two $`R_i`$, at most $2^n$. For the current index set $I'$ of size $r$, initially all indices, put $`W=(\prod_{i\in I'}R_i)^{1/(r-1)}`$. Initially $W\le4\cdot2^n e^{-U}$. While some $`R_i>W`$, remove it and recalculate $W$. The value decreases, and the process stops with $r\ge2$ since for two entries neither can exceed their product. Now take

~~~math
                 0\le b_i\le \lfloor4q W/R_i\rfloor
                                    \qquad (i\in I')
~~~

and zero elsewhere. There are more than $(4q)^r W$ integral vectors, whereas $`\sum_i b_i y_i`$ occupies an integer interval of length at most $4q r W$. Two vectors give the same value. Their nonzero difference belongs to a box of at most $(8q+1)^r W$ possible differences. Summing over the $`O_q(n^q)`$ rounded lists proves the claim. This argument permits unequal magnitudes and does not require a lower bound for their ratios.

### Controlling the signed sums before choosing the prime

For an integer $t$ let $T=t\ln 2$. Consider inputs with $`2^{t-1}<|A|\le 2^t`$ and $`T\le c_q n`$ for sufficiently small fixed $`c_q>0`$. The case of larger $T$ follows from $`J_q\le(q-1)\ln p`$. A collision in the first $t+1$ binary positions gives a nonzero polynomial of degree at most $t$ with coefficients $0,\pm1$. Remove initial powers of the variable and choose the leading sign. Some monic irreducible factor vanishes at $x$. Its root $\alpha$ is a unit, all its conjugates have modulus at most two, and it belongs to a list of $O(n e^{2T})$ possible roots from at most $3^{t+1}$ polynomials.

For each such $\alpha$ with more than $2^t$ binary readings at length $n$, choose $2^t+1$ distinct values. Delete every $n$-bit prime dividing the norm of any nonzero pair difference among them. Those norms have log modulus $O(n^2)$ by the conjugate bound and degree at most $n$. The number of deletions is $O(n^2 e^{4T})$. At every remaining prime our chosen lift must therefore have at most $2^t$ binary values, since reduction has image $A$.

The degree of this lift is at least $q$ for large $n$ if $`c_q`$ is sufficiently small. Indeed the monic integer polynomials of smaller degree with all roots of modulus at most two form a finite set. Roots of unity from it would force bounded order at reduction. Each other unit has a conjugate of modulus greater than one by Kronecker's theorem, and every $k$-th power there has distinct binary subset sums when the modulus raised to $k$ is at least two, by geometric domination. Taking a common $k$ for the finite set proves the assertion.

Lift any candidate $`z_i`$ to $`Z_i=\alpha^i+2V_i`$ with $`V_i`$ a difference of two binary readings. There are at most $e^{2qT}$ choices of the tuple. Crucially, **each tuple is linearly independent over the rationals**. In a primitive integral relation, reducing modulo two in $\mathbb Z[\alpha]$ gives a nontrivial relation on the first $q$ powers, impossible because these are part of the integral power basis of this order.

Take

~~~math
             U=(2q+2)T+(q+7)\ln n .
~~~

For every lift, tuple and candidate $c$ from the product argument, delete the prime divisors of the nonzero absolute norm of $`\sum_i c_i Z_i`$. Its logarithm is $`O_q(n^2)`$, so it has at most $`O_q(n)`$ prime divisors of $n$ bits. The number of deletions for this $t$ is at most

~~~math
             O_q\left(n^{q+2} e^{(2q+2)T} 2^n e^{-U}\right)
                         =O_q(2^n/n^5).
~~~

At a surviving prime $`J_q\ge(q-1)U`$ would give a relation from the list. Since $a\ne0$, reducing $`\sum_i c_i Z_i`$ would then give zero, contrary to the deletions. Sum over $t$ including the earlier pair deletions, choosing $`4c_q<\ln2`$. Since $T\le S+\ln2$ and $S\ge\ln n$, this proves (5).
