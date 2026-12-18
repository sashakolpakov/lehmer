# Angular sampling for full binary collision words and reversed isogenies

Put $n=\lceil\log_2 p\rceil$ at an odd prime, let $x\in\mathbb F_p^\times$ have order at least $n$, and let $g=n^{-1}\ln |S_n(x)|$ for the ordinary subset sums of its first $n$ powers. All prime statements below concern sufficiently large primes. No restriction is placed on the number of ones in a tested binary word.

**Exact lifting.** Fix $c<2\ln2$. If $g\le c\ln\ln n/\ln n$, then for one nontorsion reciprocal unit $\alpha$ reducing to $x$, two complete binary words agree at $x$ exactly when they agree at $\alpha$. The same holds if the digits are integers in $[0,n^\beta]$, for any fixed $\beta\ge0$ with $(\beta+1/2)c<\ln2$. In particular one ordinary collision that fails after reversal forces
~~~math
             \liminf g\,\frac{\ln n}{\ln\ln n}\ \ge\ 2\ln2
~~~
along any sequence exhibiting such a failure. Earlier simultaneous lifting used the maximum of a collision polynomial on the unit circle, which can be its full digit weight. [Maximum-norm lifting criterion](../2026-12-17/a-common-factor-for-larger-families-of-ordinary-binary-collisions.md)

**Two-isogenies inside the ordinary support.** Write $\Phi_2$ for the classical cyclic modular polynomial at level two. The complete support can be tested after multiplication by seven. If $\Phi_2(7a,7b)=0$ in $\mathbb F_p$ for some $a,b\in S_n(x)$, then every sequence of these marks satisfies
~~~math
           \liminf g\,\frac{\ln n}{\ln\ln n}\ \ge\ \frac{\ln2}{2}.     \tag{1}
~~~
There is a stronger bound for an edge joining a word to its own reversal. Let $L=n-1$, $h=\lfloor L/2\rfloor$ and
~~~math
 K(T)=7T^{-h}(1+T^{-1})^{L-2h},\qquad A^*(T)=T^L A(T^{-1})
~~~
for a binary word $A(T)$ of length $n$, allowing zeros at both ends. If
~~~math
                  \Phi_2\big(K(x)A(x),K(x)A^*(x)\big)=0,             \tag{2}
~~~
then the right side of (1) improves to $\ln2$. For the primes $X=2^{n-1}<p<2X$, at most $X^{0.0263}$ primes admit a mark as in (2) with $g\le1/55$, for sufficiently large $X$. The earlier test on two independently chosen words in $n^{-1}S_n(x)$ has a different normalization and counted up to $X^{0.053}$ primes at this rate. [Normalized support and exceptional primes](ordinary-binary-support-at-hecke-returns-near-the-order-three-elliptic-point.md#testing-the-entire-ordinary-binary-support-for-a-two-isogeny)

## Sampling the logarithmic size of arbitrary words

Let $P$ be the monic minimal polynomial of an algebraic unit $\alpha$ with degree $d$ and $H=\ln M(P)\le H_0$ fixed as an upper bound. For $d\le n\le d^2$, write $z_i$ for its conjugates and set $w_i=z_i$ if $|z_i|\le1$ and $w_i=1/\bar z_i$ otherwise. Take an arbitrary fixed number of polynomials $A$ of degrees below $n$ with real coefficients of absolute value at most $B\ge1$. Include their width-$`n`$ reversals in the list. There is a simultaneous upper bound
~~~math
 \frac1d\sum_i \ln\max\left(1,\max_A |A(w_i)|\right)
 \le \ln B+\frac12\ln\left(\frac{C n^2\ln(2d)}{d}\right),           \tag{3}
~~~
where $C$ depends only on the number of words and $H_0$. The crude bound is $\ln(Bn)$ for all $n,d$.

Use the Poisson probability measure at each $w_i$, with a point mass at any boundary point, and let $\mu$ be their mean. Its Fourier coefficients have squared moduli $b_k=|d^{-1}\sum_i w_i^k|^2$. The smoothed discriminant estimate gives $\sum_{k\le d^2} b_k/k\ll_{H_0}\ln(2d)/d$. [Discriminant bound and the Poisson measures](the-first-prime-hecke-coefficient-after-a-drop-in-the-ordinary-scores.md#a-prime-mean-square-for-the-coefficient-excess)

Partition the circle into $4n$ arcs $I_j$ of equal length in turns. The normalized Fejér kernel $F_n(t)=n^{-1}|\sum_{a<n} e^{2\pi iat}|^2$ is $\gg n$ when the circular distance to zero is at most $1/(4n)$. Pairs in the same arc have this property. Integrating against $\mu\times\mu$ gives
~~~math
 \sum_j\mu(I_j)^2
 \ll n^{-1}\left(1+\sum_{k\lt n}b_k\right)
 \ll n^{-1}+\frac{\ln(2d)}d .
~~~

On the circle put $f=\max(1,\max_A |A|)$ and $f_j=\sup_{I_j}f$. One has $\sum_j f_j^2\ll B^2 n^2$. In fact the sum of the suprema of $|A|^2$ is bounded by $4n\int|A|^2+\int |(|A|^2)'|$ in the angle coordinate measured in turns. Cauchy–Schwarz, Parseval and the degree bound give $\int |(|A|^2)'|\le 4\pi n\int|A|^2$ and $\int|A|^2\le nB^2$. Sum over the fixed list.

The logarithm of the maximum inside (3) is subharmonic and bounded above by the Poisson extension of $\ln f$. Writing $r_j=\mu(I_j)$ and omitting zero masses, concavity gives
~~~math
 2\int \ln f\,d\mu\le \sum_j r_j \ln(f_j^2/r_j)+\sum_j r_j\ln r_j
 \le \ln \sum_j f_j^2+\ln\sum_j r_j^2 .
~~~
This proves (3). At outer conjugates $`|A(z_i)|=|z_i|^L |A^*(w_i)|`$ since coefficients are real. Thus the logarithmic norm bound for a single nonvanishing word is $LH$ plus $d$ times (3).

## The all-prime estimates

It suffices to work along sequences with $g\le c\ln\ln n/\ln n$ for a fixed positive $c$. The inverse theorem gives one marked reciprocal unit with $H=o(1)$ and $d/n\le(c+o(1))/\ln n$. Indeed, for $v=\ln(1/g)$ it gives $(d/n)(v-\ln v-O(1))\le g+O(g^3)$ and $v\ge(1-o(1))\ln\ln n$. This is the only use of an inverse theorem in the all-prime proofs. [Joint measure and degree bounds](../2026-12-15/how-many-collision-factors-can-occur-at-a-slow-prime-multiplier.md#the-simultaneous-cost-of-the-degree-and-measure)

When $d\le n/(\ln n)^2$, the crude bound $d\ln(Bn)=o(n)$ holds for $B\le n^{O(1)}$. Otherwise $\ln d=(1+o(1))\ln n$ and $n\le d^2$. In (3) the total logarithmic sampling cost for $B=n^\beta$ is therefore at most $(c(\beta+1/2)+o(1))n$ in both cases. A nonzero native difference of two words with digits in $[0,n^\beta]$ has positive integral absolute norm and cannot vanish at $x$ if this norm is below $p$. This proves exact lifting. Native equality implies equality after reversal by the automorphism $\alpha\mapsto\alpha^{-1}$, and both equalities then reduce modulo $p$. This proves the stated consequence about reversal.

The constant term $\Phi_2(0,0)=-54000^3$ is prime to seven. At the native unit, $\Phi_2(7A,7B)$ is thus a nonzero algebraic integer for arbitrary binary words, by reduction at any prime above seven. The sum of the absolute coefficients of $\Phi_2$ is an absolute constant, and the total degree is four. Consequently its absolute norm has logarithm at most $4LH$ plus four times the sampling cost at $B=1$ and $O(d)$, by including $A,B$ and their reversals. If the isogeny holds at $x$, this upper bound must be at least $\ln p$. The inequality $2c\ge\ln2$ follows on taking a limit, proving (1). [Explicit polynomial at level two](ordinary-binary-support-at-hecke-returns-near-the-order-three-elliptic-point.md#complex-separation-near-the-elliptic-point)

For (2) use $K(T^{-1})=T^L K(T)$ and symmetry of $\Phi_2$. Thus the native value is fixed by $\alpha\mapsto\alpha^{-1}$ and lies in the degree-$`d/2`$ field $\mathbb Q(\alpha+\alpha^{-1})$. It remains integral and nonzero by the same test at seven. At each embedding the maximum of one and the magnitudes of the two arguments is at most $`14\max(|z_i|,|z_i|^{-1})^{\lceil L/2\rceil}\max(1,|A(w_i)|,|A^*(w_i)|)`$. Its norm logarithm in the fixed field is therefore at most $4\lceil L/2\rceil H$ plus twice the sampling cost and $O(d)$, using $\sum_i|\ln|z_i||=2H$. $\mathbb Z[\alpha]$ has the marked prime given by $x$. Extend it to the ring of integers by lying over, and then restrict to the fixed field. Divisibility of the fixed-field norm by $p$ now implies $c\ge\ln2$.

Finally, at a mark with $g\le1/55$ the inverse supplies $d<n/316$, $H<3/160$ and $|S_n(\alpha)|\le e^{nt}$ with $t=1/55+10^{-7}$. In a dyad there are $e^{o(n)}$ candidate polynomials by the bounded-measure counting theorem. For each polynomial, reversal gives a well-defined map on its distinct native word values, since $`A^*(\alpha)=\alpha^L A(\alpha^{-1})`$. One representative per native value suffices for every possible hit (2), even when reduced values merge. For each representative the crude norm bounds above cost $O(n\ln n)$ in the logarithm, hence at most $O(\ln n)$ primes of the dyad. Multiplication gives $X^{t/\ln2+o(1)}<X^{0.0263}$. The same argument at smaller fixed input rates gives $O_\varepsilon(X^\varepsilon)$ exceptional primes for any prescribed $\varepsilon>0$. [Fixed inverse and counting input](ordinary-binary-support-at-hecke-returns-near-the-order-three-elliptic-point.md#testing-the-entire-ordinary-binary-support-for-a-two-isogeny)

The support condition in (2) is tested in the original field using a single binary word. Existence of such an edge for every slow multiplier, and an unconditional positive exponential rate for the remaining multipliers, remain open.


## A fixed positive rate at every prime from higher-order contact in the original normalized support

Take any two ordinary binary words $A(T),B(T)$ of width $m$. Normalize both supports by $m$, with $p\nmid m$. Write
~~~math
 U(T)=m^4\Phi_2(A(T)/m,B(T)/m)\in\mathbb Z[T].
~~~
For an integer $x_0$ reducing to $x$, test whether $U\in(p,T-x_0)^k$ in $\mathbb Z[T]$. Equivalently, for every $0\le j<k$, the coefficient of $Z^j$ in $U(x_0+Z)$ must be divisible by $p^{k-j}$. This is independent of the chosen representative. The case $k=1$ is the original normalized-support edge condition.

At every sufficiently large prime, if $m=n$ and some pair of full words passes with $k\ge0.019\ln n$, then $|S_n(x)|>e^{n/55}$. The same conclusion holds for longer tested words whenever
~~~math
        4(m-1)(3/160)+\frac n{316}(4\ln m+\ln C_2)\lt k\ln p,          \tag{4}
~~~
where $C_2$ is the sum of the absolute coefficients of $\Phi_2$. For example $k=\lceil\ln n\rceil$ permits even $m=8kn$ at sufficiently large primes. The growth conclusion concerns the original $n$ positions in both examples.

Indeed at a putative slow input choose the marked unit supplied by the fixed inverse, with $d<n/316$ and $H<3/160$. The element $U(\alpha)$ in the ring of integers of its number field $K$ is nonzero: at a conjugate with modulus at most one, both normalized word values belong to the closed unit disk, where the constant term of $\Phi_2$ dominates. Its absolute norm has logarithm at most $4(m-1)H+d(4\ln m+\ln C_2)$ by the bound on the words at every conjugate. [Unit-disk bound and archimedean norm estimate](ordinary-binary-support-at-hecke-returns-near-the-order-three-elliptic-point.md#testing-the-entire-ordinary-binary-support-for-a-two-isogeny)

The surjection $\mathbb Z[\alpha]\to\mathbb F_p$ at $x$ defines a prime ideal. By lying over, some prime ideal $\mathfrak P$ of the full ring of integers lies over it. Both $p$ and $\alpha-x_0$ belong to $\mathfrak P$. The tested ideal inclusion gives $U(\alpha)\in\mathfrak P^k$, so $p^{kf}$ divides its absolute norm, where $f\ge1$ is the residue degree of $\mathfrak P$. This argument permits ramification and primes dividing the index of $\mathbb Z[\alpha]$. The resulting lower bound $k\ln p$ contradicts (4). At $m=n$ use $4/316<0.019\ln2$ to get the stated constant. At $m=8kn$ with $k=\lceil\ln n\rceil$ use $32(3/160)+4/316<\ln2$. Proving such contact occurs for the remaining slow multipliers is open.
