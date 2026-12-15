# A variable prefix for slow binary subset sums

Let $x$ be a reciprocal nontorsion algebraic unit of degree $d$ with minimal polynomial $P$ and Mahler measure $M<1.177$. Let $Y_n(x)$ be the number of distinct sums of subsets of $1,x,\ldots,x^{n-1}$. Write $m=R_1R_2$ for the product of the two largest conjugate moduli, counting multiplicities, and put

~~~math
 J=2+\log\left(dM^2/|\mathrm{disc}(P)|^{1/d}\right),\qquad
 t=\min\left(\frac{n}{2d},\frac1{\log m}\right).
~~~

For every $\eta>0$ there are effective constants $c_\eta>0$ and $d_\eta$ such that for $d\ge d_\eta$ and every $n>18d$,

~~~math
 Y_n(x)\ \ge\ m^n\, n^{c_\eta d/(J\log d)}
                     \big(e^{-1-\eta}t\big)^d.                         \tag{1}
~~~

In particular the prefactor relative to the exponential and polynomial terms exceeds $A^d$ for every fixed $A>0$ along a sequence with $m\to1$ and $n/d\to\infty$. The width and the source can vary simultaneously. The bound follows by choosing the number of initial power bases that retain every one of their distinct subset sums. [Fixed-prefix bound and separated-root construction](a-growing-number-of-conjugates-in-the-same-binary-subset-sum.md)

## Keeping several initial power bases

Write $q=\lfloor t\rfloor$, $\ell=qd$ and $N=n-\ell$. Then $N\ge n/2>9d$. For large $d$ reciprocity implies $R_2\ge1$, so $1<m\le M$. Also $\log M\le d\log m$. Voutier gives $\log M>(\log\log d/\log d)^3/4$. Consequently $q\le d^2$ for all sufficiently large $d$, uniformly in $x,n$. This keeps $\log(\ell+d)=O(\log d)$ even when the prefix choice depends on the source. [Voutier, *An effective lower bound for the height of algebraic numbers*](https://arxiv.org/abs/1211.3110)

The $\ell$ positions form $q$ consecutive rational bases, so there are at least $(q+1)^d$ distinct prefixes. Indeed their support size dominates the number of rationally independent sublists, by deletion and projection along the last vector. An independent sublist of size $j$ has at least $q(d-j)$ extensions because every one of the bases spans. Counting ordered sublists and dividing by $j!$ gives at least $q^j\binom dj$ of size $j$. Summing proves the bound. Signed digits give the same cardinality by affine rescaling. [Independent sublists and ordinary binary support](binary-subset-sum-minima-through-width-48.md#excluding-all-degrees-above-eight)

Choose a conjugation-closed list of one or two strong roots as in the fixed-prefix construction and write $`s\in\{1,2\}`$ for its real dimension and $V$ for its product of moduli. For any sufficiently small fixed $\epsilon>0$ that construction supplies $k\asymp\epsilon d/(J\log d)$ additional conjugates of log modulus in $[0,C/d]$, closed under conjugation, and a rounding polynomial of degree $P_0\le C d$ with tail below $1.98$. The angular separations give a Fourier window $L\le d$ with $L\max_i\log |g_i|\le1/8$. The weak conjugates stay an absolute distance in phase from the strong ones. The estimates on the window and filter are uniform as $\epsilon$ decreases because one can discard pairs of weak roots before interpolation. [Selection and exact correction of the roots](a-growing-number-of-conjugates-in-the-same-binary-subset-sum.md#correcting-the-values-at-actual-conjugates)

Here is the packing estimate with the changed prefix length. In the $N$ suffix positions, keep the last $s$ for the strong coordinates. The rest contains at least $cN/L$ full blocks of length $2L-1+s$, since $N>9d$ and $L\le d$. In each block the separated Fourier matrix supplies a weak ball of radius $c\sqrt L$ with strong projection zero. The blocks together supply a weak cube of side $cn/\sqrt{Lk}$. The final $s$ positions supply strong-coordinate volume at least $c V^{N-1}$ in the inverse power basis. Each point there has a fiber containing a translate of the weak cube. The positive rounding margin supplies a signed suffix at maximum-coordinate error $C(P_0+1)^s$ on the strong roots and $2P_0$ on the weak ones. [Suffix control and inverse power basis estimates](volume-and-prefix-packing-for-separated-nearly-unit-conjugates.md#volume-of-the-continuous-suffix)

After division by $x^\ell$, the difference of two signed prefixes has weak coordinate moduli at most $2\ell$. In the strong inverse power basis it has maximum norm at most $2^{s+1}\binom{\ell+s}{s}$, by summing the bound on the inverse powers through $\ell$. Let $K$ be the symmetric product box of these bounds. Choose a maximal collection of projected signed suffix endpoints with all distinct differences outside $K$. Every signed suffix endpoint belongs to a chosen translate of $K$, by maximality. Enlarging those boxes by the rounding errors covers the entire continuous region just constructed. With $D=2+\ell+P_0$, the enlarged boxes have side lengths at most $CD^s$ in the strong and $CD$ in the weak coordinates. Every chosen suffix can follow every distinct field-valued prefix since different suffixes cannot cancel a normalized prefix difference. Therefore

~~~math
 Y_n(x)\ \ge\ (q+1)^d V^{N-1}
    \left(\frac{c}{D^s}\right)^s
    \left(\frac{c n}{D\sqrt{Lk}}\right)^k
 \ \ge\ (q+1)^d V^N n^k\exp[-C(k+1)\log d].                          \tag{2}
~~~

The second inequality uses $V\le1.177$, $L,k\le d$ and $\ell\le d^3$. All constants in the loss are absolute. [Packing by normalized prefix differences](volume-and-prefix-packing-for-separated-nearly-unit-conjugates.md#rounding-and-excluding-prefix-differences)

## The mixed real and complex case

If one real exterior root with $R_2=1$, two real roots, or a complete nonreal pair accounts for $m$, use $V=m$ in (2). In the remaining case the two largest moduli can be represented by one real root of modulus $v$ and one member of a nonreal pair of modulus $r>1$. Apply (2) to the singleton $V=v$. The conjugation-closed triple has product $V_3=vr^2\le M$ and $V_3^3<2$. Its mixed-volume packing theorem supplies a binary alphabet on the $N$ suffix positions of size at least $cV_3^N$ with an absolute $c>0$. Indeed the dimension is three and every other parameter in the theorem's prefactor is bounded absolutely. In its three embedding coordinates, let $K_3$ be the binary attractor of the inverse conjugates starting at exponent one. Distinct chosen suffix values have differences outside $K_3-K_3$. Every binary prefix divided by $x^\ell$ uses exponents $-\ell,\ldots,-1$, so its projection lies in $K_3$ regardless of $q$. This gives $Y_n(x)\ge c(q+1)^d V_3^N$. [Mixed-volume bound and the excluded difference set](../../research/lehmer-mahler-measure/mixed-volumes-and-independent-blocks-of-binary-powers.md#packing-words-and-keeping-the-whole-first-basis)

Taking the geometric mean with (2) gives the same lower bound with $m=vr$ and the power $n^{k/2}$. Thus in both cases one can retain $n^{k/2}$. Because $J\ge2$, choose $\epsilon$ sufficiently small and then $d_\eta$ sufficiently large that the entire loss, including the constant in the triple estimate, is at most $\exp(\eta d)$. For a suitable $c_\eta>0$ we have $k/2\ge c_\eta d/(J\log d)$. Finally $(q+1)m^{-q}\ge t/e$ since $q+1\ge t$ and $q\log m\le1$. This proves (1).

## A necessary inequality at every competing width

Let $\tau=1.176280818\ldots$ be Lehmer's number. At a width with $Y_n(x)\le Y_n(\tau)$ the established upper bound $Y_n(\tau)\le43n^8\tau^n$ and (1) give

~~~math
 n\log(\tau/m)
 \ \ge\ d\big(\log t-1-\eta\big)
      +\left(\frac{c_\eta d}{J\log d}-8\right)\log n-\log43.            \tag{3}
~~~

This holds at every such width subject to $d\ge d_\eta$ and $n>18d$, including every minimizer meeting these hypotheses. It transfers to each short prime-field width whose binary equality partition agrees with that of $x$. Along sequences with $m\to1$ and $n/d\to\infty$, the first term divided by $d$ tends to infinity. The right side divided by $n$ can still tend to zero. A uniform positive exponential rate on the full prime-field problem remains open. [Upper bound at the comparison source and transfer to the prime cycle](a-growing-number-of-conjugates-in-the-same-binary-subset-sum.md#consequence-in-a-prime-cyclic-group)
