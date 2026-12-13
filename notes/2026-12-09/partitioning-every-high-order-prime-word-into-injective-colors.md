# Partitioning every high-order prime word into injective colors

Let \(n=\lceil\log_2p\rceil\). Color the first \(n\) positions at \(x\in\mathbb F_p^\times\), requiring that all binary subset sums within any single color are distinct. Write \(\chi_n(x)\) for the minimum number of colors. At **every sufficiently large prime**, uniformly for \(\operatorname{ord}_p(x)>\sqrt p\),
\[
             \chi_n(x)\ll \frac{(\ln n)^4}{(\ln\ln n)^3}.               \tag{1}
\]
This covers every position simultaneously. The argument uses Dobrowolski's degree-dependent measure bound. If all nontorsion algebraic units have logarithmic Mahler measure at least \(h>0\), the same construction gives \(O((1+1/h)\ln n)\) colors. In the opposite direction, any uniform constant upper bound \(k\) in (1) would give at least \(2^{n/k}\) distinct sums since one color has at least \(n/k\) positions. [Exact coloring for a Salem or Pisot source](how-many-colors-make-each-binary-subset-sum-unique.md) · [Dobrowolski's lower bound](https://doi.org/10.4064/aa-34-4-391-401)

The order of magnitude in (1) can also be obtained by repeatedly extracting a dissociated subset from the remaining mask using the earlier arbitrary-mask bound. The construction here gives (2) in terms of a particular factor's expanding and contracting conjugates, and uses periodic groups of residue classes on explicitly bounded intervals. [Earlier arbitrary-mask bound](../../solved-conjectures/research/lehmer-mahler-measure/binary-subset-sums-on-arbitrary-masks-of-geometric-powers.md)

## How many colors an algebraic model needs

Write \(a\) for a nontorsion algebraic unit, \(H=\ln M(a)>0\), and \(j\) for the smaller of the counts of its strictly expanding and strictly contracting conjugates, with both members of each complex pair counted. Put
\[
        B(j)=\tfrac12\big((j+1)\ln(j+1)-j\ln j\big).
\]
At every native width one may use \(k=\max(1,\lceil B(j)/H\rceil)\) colors. To see the separation estimate, suppose a unit \(b\) is a root of a signed polynomial, with coefficients in \(\{-1,0,1\}\). Strip any initial monomial, and reverse the polynomial so that its constant coefficient has modulus one and its roots include the inverses of the conjugates of \(b\). For \(0<r<1\), Jensen's formula and Parseval bound the sum of the positive parts of \(\ln(r|\beta|)\) over these conjugates by
\[
        \tfrac12\ln\sum_{i=0}^{m-1}r^{2i}<-\tfrac12\ln(1-r^2),
\]
where \(m\) is the signed word length. The contribution from the \(j_b^+\) expanding conjugates is at least \(\ln M(b)+j_b^+\ln r\). Optimizing at \(r^2=j_b^+/(j_b^++1)\) gives \(\ln M(b)< B(j_b^+)\). Reversing again gives the same inequality with the contracting count \(j_b^-\), since \(b\) is a unit.

Choose \(q=ke\), where \(e=[\mathbb Q(a):\mathbb Q(a^q)]\), by the divisibility iteration in the linked color construction. Then \(b=a^q\) has measure logarithm \(kH\) and its expanding and contracting counts are those of \(a\) divided by \(e\). Since \(B\) is increasing, \(kH\ge B(j)\) rules out every signed relation at \(b\). Color the \(q\) residues in consecutive groups of \(e\). Inside one group the \(e\) residue classes are independent over \(\mathbb Q(b)\), and each single class has distinct binary sums by the preceding separation. This proves the native upper bound. In particular \(B(j)\le(1+\ln(j+1))/2\).

## Passing to an arbitrary high-order multiplier

For large \(n\) take \(t=\lfloor n/(10\ln n)\rfloor\). If there is no nonzero signed relation in the first \(t\) positions, divide the word into consecutive blocks of length at most \(t\) and assign each a different color. Scaling by a power of \(x\) preserves injectivity in each block, so this uses \(O(\ln n)\) colors.

Otherwise fix one such relation, remove its initial monomial and normalize its leading coefficient. The result \(F\) is monic with constant coefficient \(\pm1\). Some monic integral irreducible factor \(P\) satisfies \(P(x)=0\bmod p\). Put \(d=\deg P\), choose a root \(a\), and write \(H=\ln M(P)\). We have \(d\le t\) and \(H\le\ln M(F)\le\tfrac12\ln t\) by Jensen and Parseval. A cyclotomic \(P\) of degree \(d\) gives an order dividing its index, which is at most \(2d^2\) by \(\varphi(v)\ge\sqrt{v/2}\). Hence the order hypothesis rules out a cyclotomic \(P\).

Divide the word into consecutive blocks of length at most
\[
       m=\min\left(n,\left\lfloor\frac{n}{4\max(1,H)}\right\rfloor\right).
\]
Every signed polynomial \(G\) of degree below \(m\) with \(G(x)=0\bmod p\) is divisible by \(P\) over the integers. Otherwise \(G(a)\ne0\) is an algebraic integer of nonzero norm divisible by \(p\), while
\[
         \ln|N(G(a))|\le d\ln m + mH
                    \le n/10+n/4 < (n-1)\ln2\le\ln p.
\]
The estimate bounds the value at each conjugate \(\beta\) by \(m\max(1,|\beta|)^m\). All binary collisions in each translated block therefore lift to that same algebraic model. Color each block by its native coloring and use separate palettes for distinct blocks. There are \(O(1+H)\) blocks. Altogether this proves the more informative estimate
\[
              \chi_n(x)\ll (1+H)\big(1+B(j)/H\big)                     \tag{2}
\]
whenever the initial short relation exists. Dobrowolski gives \(1/H\ll (\ln n/\ln\ln n)^3\) uniformly for these degrees, with bounded degrees absorbed in the constant. Since \(B(j)\ll\ln n\) and \(H\le\tfrac12\ln n\), (1) follows. Under the stated positive gap, insert \(1/H\le1/h\) instead.

For comparison, the same chromatic number equals two for all but \(O(n3^{\lceil n/2\rceil})\) multipliers at every odd prime of sufficiently large size. Two consecutive blocks of length at most \(\lceil n/2\rceil\) work unless \(x\) is a root of one of fewer than \(3^{\lceil n/2\rceil}\) nonzero signed polynomials of that length. The elementary degree bound counts all such roots. One color is impossible because \(2^n>p\). The uniform question concerns the remaining multipliers as well.
