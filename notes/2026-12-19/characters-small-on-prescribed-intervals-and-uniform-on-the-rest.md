# Characters small on prescribed intervals and uniform on the rest

Let $\alpha$ be a nontorsion algebraic unit of degree $D$ with $H=\ln M(\alpha)\to0$. Let $G$ be a finite quotient ring of $O=\mathbb Z[\alpha]$ of size $g$. We consider additive characters of $G$ on the powers of $\alpha$ through width $N$. No hypothesis on pressure at the critical value is required.

We can require the phases to be as small as $N^{-A}$ on prescribed intervals for any fixed $A\ge2$. Almost all characters meeting these restrictions have equidistributed phases on the remaining sites in the regime below. The estimate also permits **joint** equidistribution of shifted phases, and gives a count in the original prime cycle.

## The estimate

Partition $[0,N)$ into $m$ nonempty integer intervals, designating each either fixed or free. Let $I$ be the union of the fixed intervals and $J$ the union of the free ones. Write $w=|J|>0$ and

~~~math
 \begin{aligned}
    R&=mD\ln(6N)+(NH-\ln g)_+ ,
    \\ \mathcal B&=\{\chi\in\widehat G:
           |1-\chi(\alpha^i)|\le N^{-A}\text{ for every }i\in I\}.
 \end{aligned}
~~~

Here and below the argument of a character denotes reduction into the quotient. There is an absolute upper bound on $H$ for the following estimates. Constants may depend on $A$.

**Theorem.** The count satisfies

~~~math
             \boxed{\displaystyle
                 \ln|\mathcal B|=\ln g-|I|H+O_A(R).}                 \tag{1}
~~~

For each free interval $B$ we allow a test

~~~math
          X_B(\chi)=\sum_{i\in B}
             \Re\big(c_i\chi(\alpha^i U_B(\alpha))\big),
                            \qquad |c_i|\le1 ,
~~~

where $U_B$ is an integral Laurent polynomial of coefficient one-norm at most $N^A$, with $U_B(\alpha)\ne0$. Every term $i+l$ used at each nonzero $c_i$ must stay in $B$ for all exponents $l$ of $U_B$. Set $X=\sum_B X_B$. For $0<\lambda\le1$ and a uniform character in $\mathcal B$,

~~~math
 \boxed{\displaystyle
       \ln\mathbb E_{\mathcal B}\exp(\lambda H X)
           \ \le\ C_A R+CwH\big(e^{-c/\lambda^3}+H\lambda^2\big) .}   \tag{2}
~~~

In particular if $R=o(wH)$, for each fixed $\epsilon>0$ the fraction with $|X|>\epsilon w$ is at most $\exp(-c_\epsilon wH)$. Choose a sufficiently small fixed $\lambda$ and apply exponential Markov to both signs. Thus any $\exp(o(wH))$ tests specified before selecting the character have simultaneous error $o(w)$ for a fraction tending to one, by a union bound and a diagonal choice of the tolerance.

Taking $U_B$ to be each fixed nonzero integer and testing real and imaginary parts gives the asserted equidistribution in probability, by approximation with trigonometric polynomials. For joint observations use $U_B(T)=\sum_l a_lT^l$ with a fixed finite list of distinct offsets and fixed integer coefficients not all zero. The degree $D$ tends to infinity by finiteness of monic integer polynomials of bounded degree and bounded measure. Thus eventually the polynomial cannot vanish at $\alpha$. The number of discarded boundary sites is $O(m)$ for fixed offsets, which is $o(w)$. The tuples therefore have the joint law of independent uniform circle points in the same empirical sense.


## Counting native readings compatible with a given total

Suppose the integral digits through width $N$ have magnitudes at most $N^b$ for a fixed $b\ge1$. For each interval normalize the reading by dividing out its first power of $\alpha$. The number of distinct tuples of these native readings giving one specified total in $G$ is at most

~~~math
                          \exp(C_b R).                               \tag{3}
~~~

For every embedding $\sigma$, the total native reading lies in the disk of radius
$N^{b+1}\max(1,|\sigma\alpha|)^N$. In the real coordinates and the two coordinates for each complex pair these radii have product $N^{(b+1)D}e^{NH}$. The difference of two distinct native totals in the same fiber has absolute norm at least $g$. Indeed the principal ideal of the difference lies in the kernel ideal of the quotient and its index in $O$ is the absolute norm, by the determinant of multiplication.

Subdivide each coordinate range into

~~~math
                 K=\left\lceil 4N^{b+1}
                           \exp\big((NH-\ln g)_+/D\big)\right\rceil
~~~

equal intervals. Two totals in the same box would have difference of absolute norm at most $(2\sqrt2)^D N^{(b+1)D} e^{NH}/K^D<g$. Thus the number of possible total values is at most $K^D$.

Now fix the exact native total. At each internal cut $a$, the difference of two prefix readings divided by $\alpha^a$ is an algebraic integer. At embeddings of modulus at least one, bound it by the two normalized prefixes. At the other embeddings, bound it by the two complementary suffixes starting at $\alpha^a$. In either case its modulus is at most $2N^{b+1}$. The number of normalized prefix readings at that cut is at most $\exp(C_bD\ln(6N))$ by boxes of side $1/2$, since a nonzero integral difference has absolute norm at least one. Counting all cuts proves (3).

For a single interval of length $l$, the same side-$`1/2`$ argument without a quotient gives at most $\exp(lH+C_bD\ln(6N))$ native readings with these digits.

## The cost of fixing the phases

Use Haar probability on the dual, here uniform counting probability. For $t=\lceil N^{2A+3}\rceil$ consider

~~~math
       K_I(\chi)=\prod_{i\in I}
                 \left|\frac{1+\chi(\alpha^i)}2\right|^{2t}.
~~~

Its mean is the collision probability of the sum of $t$ independent binary readings on $I$. The support has size at most $\exp(|I|H+C_A mD\ln(6N))$ by the single-interval bound and multiplication over the fixed intervals. By Cauchy–Schwarz the mean is at least the reciprocal of this bound. Outside $\mathcal B$ at least one factor is at most $\exp(-tN^{-2A}/4)$. For $D\le N$ this contribution is negligible for large $N$, which proves the lower bound in (1). If $D>N$, again choose $t=\lceil N^{2A+3}\rceil$ as above and bound the support by $(1+t)^N$ in this case. This still gives the claimed lower bound and makes the omitted contribution negligible. For bounded $N$, partition each fixed circle into $\lceil 2\pi N^A\rceil$ equal arcs. Divide all characters in the largest common cell by one of them. This gives at least $g\lceil2\pi N^A\rceil^{-|I|}$ characters in $\mathcal B$, enough in that range.

For the upper bound, in each fixed interval $B$ choose one binary representative of every distinct native reading there. Write $P_B(\chi)$ for the average of the character of its reading over these representatives, using the original exponents. Put $P_I=\prod_{B\subset I}P_B$, with the product over the fixed intervals. Every summand in the expanded average has distance at most $|I|N^{-A}$ from one on $\mathcal B$, by telescoping. Hence $|P_I|\ge1/2$ there for $N\ge2$.

By the [binary support lower bound](a-dimension-independent-determinant-condition-for-binary-self-affine-sets.md#ordinary-subset-sums), the number of representatives on an interval of length $l$ is at least $e^{lH}$ for small $H$. Thus each coefficient in the native expansion of $|P_B|^2$ is at most $e^{-lH}$, since for a fixed difference each first reading determines the second. Applying (3) to the zero total gives

~~~math
              |\mathcal B|/g\le4\mathbb E|P_I|^2
                                \le4e^{-|I|H+C R}.
~~~

This proves (1). The next step retains this same factor $e^{-|I|H}$ when the free intervals are tested.


## The free intervals

Set $s=\lambda H$. It suffices to bound $\mathbb E |P_I|^2 e^{sX}$ since the exponential is positive. Expand using one exponential per free site, writing each real part as the sum of a character and its conjugate with conjugate coefficients divided by two. Truncate at total Taylor degree $N^2$. The sum of absolute coefficients of all omitted terms is at most

~~~math
                 \sum_{k>N^2}(sw)^k/k!\le e^{-N^2}
~~~

for large $N$, since $s\le1$. The absolute coefficient sum of $|P_I|^2$ before reduction is one. In the retained terms, all digits have magnitude at most $N^{A+2}$ and stay in their respective intervals.

On one free interval of length $l$, fix a native reading and sum absolute weights contributing to it. Upper bound by allowing all Taylor degrees and taking every $c_i=1$ in the weights. The native reading before multiplication by $U_B(\alpha)$ is uniquely determined if it exists, because $U_B(\alpha)$ is nonzero in the number field. Thus the weight is at most the largest Fourier coefficient in absolute value of the native function

~~~math
         \exp\left(s\sum_{j\lt l}\Re\chi(\alpha^j)\right)
~~~

on the compact dual of $O$. This function is nonnegative, so its mean bounds every such coefficient. The [uniform low-activity bound (1)](a-weighted-projection-and-the-inverse-cube-in-the-sparse-pressure.md#the-uniform-bound) gives the upper bound

~~~math
                \exp\{ClH(e^{-c/\lambda^3}+H\lambda^2)\}.
~~~

Indeed the logarithm of the mean per site is at most the pressure by supermultiplicativity. Here only its behavior at sufficiently small fixed $\lambda$ is needed for equidistribution.

On each fixed interval the coefficient bound remains $e^{-lH}$. By orthogonality we need only tuples with total zero in $G$. Multiplying the estimates and using (3) yields

~~~math
       \mathbb E |P_I|^2 e^{sX}
              \le e^{-N^2}+
            \exp\{-|I|H+C_A R+CwH(e^{-c/\lambda^3}+H\lambda^2)\}.
~~~

Divide by the lower bound on $|\mathcal B|/g$ and use $|P_I|^2\ge1/4$ on $\mathcal B$. This proves (2).


## The original prime and a set of separated frequencies

At the [selected near-minima](all-short-strides-at-one-near-minimum-in-the-original-prime.md#the-finite-conclusion) let $p$ have $n$ bits and take the selected multiplier $x$. Take $G=\mathbb F_p$, reducing $\alpha$ to $x$. Write $h$ for the log binary count per position. The [bounds on this lift](escape-of-the-perron-fourier-orbit-at-the-field-size.md#the-finite-orbit-product) give $H\sim h$, $D\ln n=o(nH)$. Thus at $N=n$, for any bounded number of intervals and $D\ln n=o(wH)$, the number of frequencies $\xi$ with

~~~math
       |1-e^{2\pi i\xi x^i/p}|\le n^{-A}\quad(i\in I)
~~~

is $p\exp(-|I|H+O_A(mD\ln n))$. The phases on $J$ have the joint equidistribution stated above. This applies also through $N=\lfloor\ln p/H\rfloor$ if the corresponding error $mD\ln(6N)$ is $o(wH)$.

In either setting of the theorem, the small phases can be imposed **while separating the remaining words in mean square**. Given any fixed $0<\epsilon<1$ and $R=o(wH)$, there is a subset of $\mathcal B$ of size at least $\exp(c_\epsilon wH)$ such that for each distinct pair $\chi,\psi$ in it,

~~~math
 \left|\frac1w\sum_{i\in J}\chi(\alpha^i)\overline{\psi(\alpha^i)}\right|
                 \le\epsilon .
~~~

For any fixed $\psi$, apply (2) to the real and imaginary parts, taking $U_B=1$ and the conjugate values of $\psi$ as multipliers. The fraction of forbidden choices is exponentially small, uniformly in $\psi$. Successively choose characters and remove the forbidden ones, including the chosen one. This proves the packing assertion. In particular their pairwise sums of squared chord distances on $J$ are between $2(1-\epsilon)w$ and $2(1+\epsilon)w$.

For a quotient by $\alpha^N-1$, the estimate constructs [periodic orbits with a prescribed active interval](one-interval-for-a-short-periodic-orbit.md). The interval size required by this method is a remaining limitation.
