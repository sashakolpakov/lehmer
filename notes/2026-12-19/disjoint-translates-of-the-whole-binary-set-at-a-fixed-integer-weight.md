# Disjoint translates of the whole binary set at a fixed integer weight

A fixed integer weight, two, gives a test using **binary words at a single constant stride**. The test compares the number of disjoint translates with the number of available words. We also give a uniform estimate for this packing problem throughout the range up to almost filling the prime cycle.

## The finite experiment

Let $p$ be an $n$-bit prime and $x\in\mathbb F_p^\times$ have order at least $n$. Put

~~~math
        A_j=\left\{\sum_{i\lt j}\epsilon_i x^i:\epsilon_i\in\{0,1\}\right\},
        \quad A=A_n,\quad R=\frac{\ln |A|}n,\quad D=\lfloor n^{1/3}\rfloor,
~~~

starting all words at position zero. Require

~~~math
                    \ln |A_D|\le D(\ln2)/128 .                       \tag{1}
~~~

For $v\in\mathbb F_p$ write $d_D(v)$ for the least degree through $D$ of a monic integer polynomial vanishing at $v$, of constant coefficient $\pm1$ and coefficient maximum at most $2^{2D}$. Use infinity if absent. For a positive integer stride $q$ require

~~~math
                      d_D(x^q)=d_D(x)<\infty .                       \tag{2}
~~~

At length $b$ use words $w$ of $b$ digits in $`\{0,\ldots,M-1\}`$, $M\ge2$. Each word gives a translate

~~~math
       C_w=\sum_{i=0}^{b-1}w_i x^{qi}+(x^{qb}-2) A
                       \quad\text{in }\mathbb F_p .                  \tag{3}
~~~

Let $P(q,b,M)$ be the largest number of these $M^b$ words one can keep with their translates pairwise disjoint. Coincident translates count at most once.

**Fixed-stride criterion.** Uniform exponential growth of the ordinary binary sums is equivalent to the following assertion.

> There is an absolute positive integer $q$ such that for every sufficiently large $n$, at every input (1)–(2), for at least half the integers $\lceil n/(2q)\rceil\le b\le\lfloor n/q\rfloor$ one can keep at least $2^{0.99b}$ binary words in (3).

The fraction $0.99$ can be replaced by any fixed number strictly between zero and one. Under failure of uniform growth there are inputs with $R\to0$ satisfying (1)–(2) for **every** stride through $(\ln n)^5$, on which every fixed stride gives $\ln P(q,b,2)=o(b)$ on the entire indicated interval. Proving the asserted packing for some fixed stride remains open.

## Estimates at the original prime

Take $1\le q\le(\ln n)^5$ subject to (2) and let

~~~math
        B_q=\left\lfloor
             \frac{\ln p-\ln|A|-n^{2/5}}{q R}\right\rfloor .
~~~

Allow $2\le M\le\exp((\ln n)^6)$. For all sufficiently large $n$, $B_q\ge n/q$. For each $q$ the following assertions hold simultaneously for every integer

~~~math
                  \lceil n/(2q)\rceil\le b\le B_q
~~~

except at most $D$ values. All constants are absolute.

* The number of words one can keep satisfies

~~~math
              \ln P(q,b,M)\le b\min(\ln M,qR)+O(n^{1/3}(\ln n)^6).
                                                                         \tag{4}
~~~

* For $t=M e^{-qR}\le1$, there is an absolute constant $C$ such that

~~~math
        \boxed{\displaystyle
        \ln P(q,b,M)\ge b\ln M-Cb\,t^2\ln(2/t).}                    \tag{5}
~~~

  If $4M\sqrt b\le e^{qR}$, **all** words work.

* For $M\ge C e^{qR}\sqrt{\ln(2b)}$ one has

~~~math
              \boxed{\displaystyle
              \ln P(q,b,M)=b qR+O(n^{1/3}(\ln n)^6).}               \tag{6}
~~~

* In particular with $M\ge C e^{qR}\sqrt{\ln(2B_q)}$ in the permitted range one may take $B_q-D\le b\le B_q$ so that disjoint translates cover at least $p\exp(-O(n^{2/5}))$ elements. This lower bound is on the size of the union. It need not be a positive fraction of the cycle.

The only external geometric estimates we use are the [Euclidean lattice covering bound for convex bodies and the flat torus spectral comparison of Letwin, Reis and Rothvoss](https://arxiv.org/pdf/2610.29238), Theorem 1.2 and Corollary 4.4. The exponent two in (5) comes from the Gaussian mass estimate for the spectrum.

## Recovering the unit and its rate

An early binary collision in (1), after removing initial powers and choosing the sign, gives a monic integer polynomial with constant coefficient $\pm1$. Choose a monic irreducible factor vanishing at $x$, and let $\beta$ be a root. Its degree $d<D$ and log measure $H$ satisfy $H\le\tfrac12\ln D$ by Jensen and Parseval. It is nontorsion since a root of unity of order $v$ would have $v\ge n$ and degree $\varphi(v)\ge\sqrt{v/2}>D$.

A nonzero algebraic integer difference of two binary readings of length $D$ has log absolute norm at most $d\ln D+DH=o(n)$. If the readings agree modulo $p$ the norm is divisible by $p$, which is impossible. Hence all the early equalities lift. The [binary lower estimate (10)](ordinary-binary-growth-at-powers-of-every-multiplier-below-the-cutoff.md#a-small-count-at-another-power) now implies $H\le(\ln2)/128$. Using $d\ln n+nH<\ln p$, the whole length-$`n`$ partition also lifts. That lower estimate and the [embedding box bound](the-height-for-splitting-a-binary-return-by-residue-classes.md#the-common-lift-and-the-cost-of-a-list-of-classes) give

~~~math
                   H\le R\le H+O(d\ln n/n),
                  \qquad H\gg(\ln n)^{-3}.                           \tag{7}
~~~

The last inequality uses the [degree lower bound](../2026-12-18/a-tauberian-test-using-only-the-first-bit-of-a-minimizing-ordinary-word.md#the-exact-series-and-its-error). These estimates also give $B_q\ge n/q$ and $qB_q\ll n(\ln n)^3$.

The degree in (2) is exactly the degree of $\beta^q$. Its minimal polynomial has coefficient maximum at most $2^d e^{qH}<2^{2D}$ for large $n$ by the elementary symmetric functions. Any polynomial in the degree test vanishing modulo $p$ at $x^q$ must vanish at $\beta^q$ by the same norm argument, now with log bound $d\ln((D+1)2^{2D})+DqH=o(n)$. This also applies at stride one. Thus $z=\beta^q$ generates the same field as $\beta$ and has log measure $qH$.


## A finite quotient detecting any overlap

In $O=\mathbb Z[\beta]$ use the finite additive quotient $O/(z^b-2)O$. Let $G$ be the subgroup generated by $1,z,\ldots,z^{b-1}$ there, and $I=|G|$. Because $z^b=2$ in this quotient, $G$ is the image of the order $\mathbb Z[z]$. Hence

~~~math
 \frac{|\mathrm N(z^b-2)|}{[O:\mathbb Z[z]]}
        \le I\le|\mathrm N(z^b-2)|,\quad
 \ln[O:\mathbb Z[z]]\le \tfrac d2\ln d+(d-1)qH .                    \tag{8}
~~~

The last estimate follows by Hadamard on the power basis, as in the [two-order calculation](one-integer-weight-for-every-relation-at-a-prescribed-power.md#the-two-orders).

For each conjugate $z_i$ discard the values $b$ for which

~~~math
                       \big||z_i|^b-2\big|<1/(10B_q).
~~~

At most one integer $b$ is discarded per conjugate. Indeed a hit implies $\ln|z_i|\ge\ln(1.9)/B_q$, whereas all permitted log moduli of the powers in a hit lie in an interval shorter than this. For all remaining $b$,

~~~math
            \ln|\mathrm N(z^b-2)|=bqH+O(d\ln n).
~~~

For moduli above four this follows by direct comparison, and for smaller ones the loss per root is $O(\ln B_q)$. Thus by (7)–(8),

~~~math
   \ln I=b qR+O(n^{1/3}(\ln n)^6),\qquad
                    I^{1/b}=\exp(qR+o(1)) .                         \tag{9}
~~~

In particular the last error is uniform even at the smallest allowed $b$.

Two words giving different elements of $G$ have **disjoint translates**. Indeed if they meet, their difference polynomial $W$ gives, for some signed binary difference $V$ of length $n$,

~~~math
                        W(x^q)+(x^{qb}-2)V(x)=0.
~~~

The corresponding algebraic expression at $\beta$ has log absolute norm, if nonzero, bounded above by

~~~math
            d\ln(bM+3n)+(qb+n)H
                   \le O(n^{1/3}(\ln n)^6)+\ln p-n^{2/5}<\ln p .
~~~

It must therefore vanish at $\beta$. Reducing modulo $(z^b-2)O$ proves equality in $G$. The same estimate shows $x^{qb}\ne2$ since $\beta$ is a unit. Consequently every translate in (3) has size $|A|$.

For the opposite bound it suffices to count the distinct unshifted readings at $z$. The triangle inequality gives absolute value at most $bM\max(1,|z_i|)^{b-1}$ in each embedding. Partition these real intervals and complex squares into boxes with each real coordinate split into at most $O(bM\exp(bqH/d))$ pieces. With a large enough absolute constant, within one box the product of the conjugate differences is less than one, so the readings there coincide by integrality of the norm. This gives an upper bound $\exp(bqH+O(d\ln(bM)))$, proving (4) together with the number of words. This upper bound requires no discarded values of $b$.

## Rotation and the number of words in one class

Let $L$ be the kernel of $\mathbb Z^b\to G$ in the indicated generators, so $\det L=I$. In the coefficient space define

~~~math
      T(v_0,\ldots,v_{b-1})=(2v_{b-1},v_0,\ldots,v_{b-2}).
~~~

Then $TL\subseteq L$. We recall the [rotation estimate for roots of two](../../research/lehmer-mahler-measure/binary-growth-at-moving-roots-of-two-in-a-prime-cycle.md#counting-and-covering-the-digit-box), giving a direct proof valid for this possibly noncyclic group. With $s=I^{1/b}$, every nonzero rank-$`k`$ sublattice of $L$ has covolume at least $(s/2)^k$. Every rank-$`k`$ sublattice of its Euclidean dual $`L^*`$ has covolume at least $(1/(2s))^k$.

For the first claim let $\rho$ minimize the $r$-th root of the covolume over sublattices of each possible positive rank $r$, taking the overall minimum. It is attained by discreteness of the exterior lattices. Write $U$ for a minimizing lattice of rank $r$. Successively adjoin $U,TU,\ldots,T^{b-1}U$. The final lattice has full rank because the shift has minimal polynomial $X^b-2$, irreducible by Eisenstein's criterion. The first $b$ shifts starting at exponent zero of any nonzero vector in the rational coefficient space are therefore independent.

At a step adding $T^i U$ project to the orthogonal complement of the span already obtained. If the rank increment is $k$, the kernel in $U$ has covolume at least $\rho^{r-k}$, using one for rank zero. The projected image therefore has covolume at most $(2\rho)^k$, by the quotient volume formula and $`\|T^i\|_2\le2`$ for $0\le i<b$. This bounds the factor by which covolume increases, since new points in the old span only decrease its covolume. Multiplication gives $I\le(2\rho)^b$. For the dual use the transpose, which preserves $`L^*`$ and satisfies the same bounds. This proves both claims.

In particular every nonzero kernel vector has length at least $s/2$. Thus $4M\sqrt b\le e^{qR}$ precludes differences of two distinct words in $L$ by (9) for large $n$.


### The spectral estimate and the two digit ranges

A lattice is weakly stable when every sublattice of positive rank has covolume at least one. By [Letwin, Reis and Rothvoss, Corollary 4.4, equation (4.6)](https://arxiv.org/pdf/2610.29238#page=19), for such a lattice $\Lambda$ of rank $b$ and every $u>0$,

~~~math
           \sum_{v\in\Lambda}\exp(-\pi\|v\|_2^2/u^2)
                    \le(1-\exp(-1/(2\mathrm e u^2)))^{-b}.
~~~

Use $\Lambda=(2/s)L$. Subtract a fixed word in one class. All the rescaled differences lie in the ball of radius $2M\sqrt b/s$. For $v_0=M/s$ and $y=1/(2\mathrm e u^2)>0$, the log size of the class divided by $b$ is therefore at most

~~~math
                         8\pi\mathrm e v_0^2 y-\ln(1-e^{-y}).
~~~

For $a_0=8\pi\mathrm e v_0^2$ take $e^{-y}=a_0/(1+a_0)$. The bound becomes

~~~math
             \psi(a_0)=(1+a_0)\ln(1+a_0)-a_0\ln a_0 .               \tag{10}
~~~

For $0<t\le1$ this is $O(t^2\ln(2/t))$ by (9). Keeping one word per class proves (5). The same bound on class size controls the number of translates through any one point, since all words hitting that point are in the same class.

For the other range, the dual of $L/(2s)$ is weakly stable. By [Letwin, Reis and Rothvoss, Theorem 1.2](https://arxiv.org/pdf/2610.29238#page=4) the maximum norm covering radius of $L$ is at most $C_0s\sqrt{\ln(2b)}$, using the expected maximum absolute coordinate of a standard Gaussian in $b$ dimensions. If $M-1$ exceeds twice the radius, every integer coset meets the digit cube by applying covering to its center translated by the negative of a coset representative. All $I$ classes are therefore attained. This gives (6) by (9) and (4).

Finally there is an allowed $b$ in $[B_q-D,B_q]$ for large $n$. The upper endpoint exceeds the lower cutoff by much more than $D$ by (7). Equation (6) gives

~~~math
       \ln(P(q,b,M)|A|)\ge
        \ln p-n^{2/5}-(D+1)qR-O(n^{1/3}(\ln n)^6).
~~~

This proves the stated size of the disjoint union. Already at stride one digits of size $O(\sqrt{\ln n})$ suffice for this conclusion.

## Proof of the fixed-stride criterion

Suppose the log measures have positive infimum $h$. At every eligible input $R\ge h$ by (7). Choose a fixed integer $q$ so large that $2e^{-qh}<1$ and

~~~math
             C (2e^{-qh})^2\ln(2/(2e^{-qh}))<0.01\ln2,
~~~

using the constant in (5) and increasing $q$ to ensure $2e^{-qh}<1/2$. The function $t^2\ln(2/t)$ is increasing there. Then (5) with $M=2$ works except for at most $D$ lengths, well below half the interval. The same argument works with any fixed target fraction below one.

Conversely, under failure take units $\beta$ of log measure $H\to0$, of smallest degree at their respective strict decreases. Every positive power preserves their degree by [relative norm descent](joint-binary-sums-and-an-exponential-interval-of-powers-at-one-prime.md#the-trial-unit). For each choose $n$ sufficiently large relative to its degree $d$. There is an $n$-bit prime with a reduction $x$ of order at least $n$ by the [degree-one prime argument](one-near-minimum-with-all-root-degrees-and-a-moving-cutoff.md#the-prime-count-with-changing-field-and-modulus). The embedding box gives $\ln |A_D|\le DH+O(d\ln D)$, so (1) holds along this sequence. The norm estimates proving (2) work with the chosen $\beta$ independently of the early factor, and show (2) for every $q\le(\ln n)^5$. Likewise $R\to0$ by the embedding box at $n$. At every fixed stride throughout the stated interval (4) now gives $\ln P(q,b,2)=o(b)$, proving the converse.

The argument uses the [comparison of ordinary binary growth with the infimum of log measures](one-early-binary-collision-and-one-prime-stride-at-every-degree.md#two-lists-in-a-prime-cycle). The new estimate for a finite system is the simultaneous packing bound (5). Its exponent still depends on $qR$, so it gives no absolute fixed stride when $R$ can tend to zero.


## An unconditional interval of successful strides

A growing stride works at **every** input (1). More precisely, let

~~~math
                     Q_n=\left(\frac{\ln n}{\ln\ln n}\right)^3 .
~~~

For every sufficiently large $n$ and every such $p,x$, all but $O(\ln n)$ primes $q\in[Q_n,2Q_n]$ satisfy (2) and give

~~~math
             \boxed{\displaystyle P(q,b,2)\ge 2^{0.99b}}            \tag{11}
~~~

for all but at most $D$ of the integers $b$ from $\lceil n/(2q)\rceil$ through $B_q$. The exceptional proportion of primes tends to zero by the prime number theorem. If the interval is instead $`[Q'_n,2Q'_n]`$ with $`Q'_n/Q_n\to\infty`$ and $`2Q'_n\le(\ln n)^5`$, the exponent $0.99$ can be replaced by $1-o(1)$.

To see this, among **all** primes at most $\log_2 d$ can fail to preserve the degree of $\beta$. The [power degree argument](../2026-12-18/discriminant-loss-at-many-prime-powers-of-one-unit.md#proof) bounds the product of the degree drops at distinct primes by $d$. When the previous prime product is $v$, the conjugates over $\mathbb Q(\beta^q)$ remain distinct after raising to $v$ since their ratios are $q$-th roots of unity. Each drop thus still costs at least its original factor in the tower of fields of successive product powers.

The [asymptotic degree bound used in (7) of the first-bit test](../2026-12-18/a-tauberian-test-using-only-the-first-bit-of-a-minimizing-ordinary-word.md#the-exact-series-and-its-error) and $d\le n^{1/3}$ give

~~~math
                R\ge H\ge(243/4-o(1))/Q_n .
~~~

The factor $27$ multiplying $9/4$ comes from the cube root in the early cutoff. Bounded degrees are harmless by finiteness. In particular $qR\ge8$ at the indicated strides. By (9) we have $s\ge e^7$ for large $n$. At $M=2$ the argument in (10) is then at most $`32\pi\mathrm e\,e^{-14}<1/4000`$. Since $\psi$ is increasing and $\psi(1/4000)<0.01\ln2$, (11) follows. On the larger intervals $qR\to\infty$ and (5) gives the last assertion.

## Where the first successful stride can lie

Assume (2) for every $q\le(\ln n)^5$, a condition attained in the construction under failure. Let $`q_*`$ be the least stride through this cutoff passing the half-interval packing requirement in the fixed-stride criterion. The preceding estimates show

~~~math
          \frac{0.99\ln2-o(1)}R\le q_*\le\left\lceil\frac8R\right\rceil .
~~~

The lower bound follows from (4) and $b\ge n/(2q)$, the upper from (10). Thus the equivalence can also be stated as boundedness of the first successful stride on this more restricted family.

The multiplicative uncertainty in this last comparison can be removed using longer digit intervals. Let $1\le k\le\ln n$ be an integer and use $M=2^k$. Replace the packing requirement by at least $2^{(k-1/2)b}$ translates at half the lengths and call the least passing stride $q_k$. Then

~~~math
      (k-1/2)\ln2-o(1)
             \le q_k R
             \le k\ln2+8+R.                                         \tag{12}
~~~

Indeed (4) gives the lower bound and $q=\lceil(k\ln2+8)/R\rceil$ belongs to the permitted range for large $n$ by (7). Then $M/s\le e^{-7}$ by (9), so (10) proves the upper bound. In particular $k\ln2/q_k$ recovers $R$ to relative error $O(1/k)$ uniformly as $k$ grows.
