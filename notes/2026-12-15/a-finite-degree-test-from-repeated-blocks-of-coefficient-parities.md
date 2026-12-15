# A finite degree test from repeated blocks of coefficient parities

Let $P$ be the monic irreducible reciprocal minimal polynomial of a nontorsion algebraic unit, of degree $d=2h$, and let $R(P)=\Delta_{d^2}(P)/\Delta_{d^2-1}(P)$ be its coefficient-shift Gram ratio. Read the parities of its coefficients from the constant term up to, and excluding, its middle coefficient. This gives a binary word $w$ of length $h$. A block is a contiguous substring, and occurrences are counted at their starting positions, with overlap.

**There is an explicit last degree for any prescribed bound on the recurrence order of one binary sequence read from $P$.** Put $m=h+1$, reduce $P$ modulo two and form the rational power series $\overline P/(1+X^m)$. Let $r$ be the degree of its reduced denominator. At any rational target $1<s<3/2$, a failure $R(P)\le s$ forces

~~~math
          m\le\frac{5r\log2-2\log(16/(3\sqrt3))}
                          {3\log((3/2)/s)} .                            \tag{1}
~~~

Thus a fixed ceiling on $r$ leaves genuinely finite work. At $r\le1$ and $s=36/25$, we complete that calculation below. For the unrestricted problem, any sequence with $M(P)\to1$ must have $r/m\to1$.

**Fix integers $k\ge1$ and $e\ge0$. Suppose at most $k$ binary blocks of length $k$ account for all but $e$ occurrences in $w$. Then $R(P)>1+2\delta(k,e)$, with the explicit positive rational $\delta(k,e)$ below, in every degree.** The allowed blocks may be chosen separately for each polynomial. Thus for this class the degree generating function counting failures at that constant margin is the zero polynomial. The result allows arbitrarily many nonzero coefficients. It also applies if $h<k$, when there are no starting positions.

For the unrestricted list there is a different stopping rule. Put $c_d=\sum_{\deg P=d}R(P)^{-d^2}$ on the admissible list and $F(z)=\sum_d c_d z^{d^2}$. If $F(q)\le B$ with $q>s>1$ and $B\ge1$, every input with $R(P)\le s$ has $d^2\le\log B/\log(q/s)$, by keeping its one positive term. The known unrestricted decay bounds $F$ through the unit circle. A bound at any fixed $q>1$ remains open. [Full series and unconditional coefficient estimate](a-finite-degree-cutoff-from-one-arc-of-the-determinant-series.md) · [Gram ratio and admissible degree lists](../2026-12-14/one-determinant-ratio-and-one-multiplier-per-degree-cutoff.md)

## Cutting off degrees using the denominator of a binary generating function

For any positive $m$ put $g=\deg\gcd(\overline P,X^m+1)$. The sequence obtained by reducing $\overline P$ modulo $1+X^m$ and periodically repeating its $m$ coefficients has generating function $(\overline P\bmod(1+X^m))/(1+X^m)$. Its shortest binary linear recurrence has order $r=m-g$. Indeed a polynomial of constant coefficient one annihilates the sequence after finitely many terms precisely when it clears the reduced denominator. This includes the zero sequence with order zero.

Use $V(Y)=(Y^2-1)^2(Y^2+1)$. Its maximum on the unit circle is $A=16/(3\sqrt3)$, by maximizing $8\sin^2(u)|\cos(u)|$. Thus $|V(z)|\le A\max(1,|z|)^6$ everywhere, by the maximum modulus principle and reciprocity up to sign. Each of $X^m-1$, $X^m+1$ and $X^{2m}+1$ has reduction divisible by $X^m+1$. Its multiplication matrix on the power basis modulo $P$ has nullity at least $g$ modulo two, so its integer determinant is divisible by $2^g$. The determinants are nonzero since $P$ has no root of unity. The first two determinants enter the resultant with $V(X^m)$ squared and the third enters once. Taking the product over the complex conjugates gives

~~~math
       2^{5g}\le |\mathop{\mathrm{Res}}(P,V(X^m))|
                     \le A^d M(P)^{6m}.                                \tag{2}
~~~

If $X^m+1$ divides $\overline P$ for $m\ge d/2$, this gives $M(P)^6\ge32/A^2=27/8$, strictly when $m>d/2$. More generally put $m=h+1$ in (2), so $d=2m-2$ and $g=m-r$. Then $3m\log R(P)\ge3m\log(3/2)-5r\log2+2\log A$. This proves (1). It can also be tested by integer arithmetic at rational $s$ by squaring the exponentiated inequality.

There is a stronger necessary asymptotic for inputs of measure approaching one. For every $j\ge1$ factor $X^{2^jm}-1$ as $X^m-1$ times the $j$ factors $X^{2^im}+1$ for $0\le i<j$. The same nullity proof gives

~~~math
                  (j+1)g\log2\le d\log2+2^j m\log M(P).
~~~

For each fixed $j$, along a sequence with $M(P)\to1$ and $m=h+1$ this gives $\limsup g/m\le2/(j+1)$. Sending $j$ to infinity proves $r/m\to1$. Conversely, just one fixed $\eta>0$ such that $r\le(1-\eta)m$ suffices for a uniform margin on that class. Choose $j$ with $(j+1)\eta>2$ and obtain $\log M(P)\ge2^{-j}((j+1)\eta-2)\log2$.

Maximal order actually occurs. If $m$ is a power of two, then $1+X^m=(1+X)^m$. For every reciprocal polynomial of even degree, an odd middle coefficient gives $P(1)=1$ modulo two, hence $r=m$. The degree-ten Lehmer polynomial also has $r=m=6$, by the Euclidean algorithm modulo two. These examples distinguish the bounded-denominator theorem from an unrestricted finite search.

### Completing the search at recurrence order one

With $m=h+1$, write $W$ for the polynomial of the half word and $`W^*=X^{h-1}W(1/X)`$ for its reversal, padding to length $h$. Write $c$ for the middle bit. Then $`\overline P=W+cX^h+X^{h+1}W^*`$. The reduced denominator has degree at most one exactly when $J=1+X+\cdots+X^h$ divides $\overline P$. Indeed the only possible linear factor of $1+X^m$ with constant term one is $1+X$. Modulo $J$, the remainder test becomes $`J\mid W+W^*+cX^h`$, which is equivalent to $`W+W^*=c(1+X+\cdots+X^{h-1})`$. Hence the half word is a palindrome if $c=0$, or the bitwise complement of its reversal if $c=1$.

In the first case $r=0$ and $R(P)>3/2$ by (2). In the second case $h$ is even, $r=1$, and (2) gives $R(P)\ge(3/2)^{h/(h+1)}$. At $s=36/25$ every $h\ge9$ is eliminated by the exact comparison $(3/2)^9>(36/25)^{10}$. On the original admissible list the only remaining degrees for the second case are therefore **8, 12 and 16**. At each of these degrees the exhaustive primitive irreducible census has minimum measure above $6/5$. The root-quotient restriction ensures primitive exponent support, since a proper substitution $Q(X^a)$ has two roots differing by an $`a`$th root of unity. This finishes the finite check. [Mossinghoff, Rhin and Wu, *Minimal Mahler Measures*](https://doi.org/10.1080/10586458.2008.10128872) · [Exact catalogue comparison](../2026-12-14/verify_stable_degree_binary_cutoff.py)

The catalogue has 1, 5 and 14 entries up to sign and reflection in those three degrees. For each entry, the existing verifier finds a coefficient of a root-power polynomial exceeding its binomial bound at measure $961/800>6/5$. The largest powers used in degrees 8, 12 and 16 are 64, 128 and 256. Run this finite check from the repository root.

~~~python
import sys
from collections import defaultdict

sys.path.insert(0, "notes/2026-12-14")
import verify_stable_degree_binary_cutoff as census

witnesses = defaultdict(list)
for degree, half in census.catalogue(census.SMALL, None):
    if degree in (8, 12, 16):
        coefficients = half + half[-2::-1]
        witnesses[degree].append(census.power_witness(coefficients))
assert {d: (len(v), max(v)) for d, v in witnesses.items()} == {
    8: (1, 64), 12: (5, 128), 16: (14, 256),
}
~~~

The degree series for the raw parity patterns, with constant coefficient one, is $(z^2+2z^4)/(1-2z^4)$ over $h\ge1$. A palindromic half has $2^{\lceil h/2\rceil-1}$ choices, and a complemented reversal adds $2^{h/2-1}$ when $h$ is even. The generating function counting admissible exceptions at $36/25$ is identically zero. The construction in the final paragraph realizes each such mask by an admissible polynomial when $d\ge8$.

## The finite graph and the multiplier

Take $h\ge k$ and a set $A$ of at most $k$ allowed blocks. Form the directed graph on $A$ with an edge when the last $k-1$ bits of one word equal the first $k-1$ bits of the next. For $k=1$ use the empty overlap. Every bi-infinite path spells a periodic binary sequence of period at most $k$. Indeed, if a bi-infinite sequence has at most $k$ distinct $k$-blocks, start its factor counts with the one empty word. At some step from length $j$ to $j+1$ for $0\le j<k$ the count must stay the same, since otherwise it would reach $k+1$. Every length-$`j`$ word then has a unique right extension. On a bi-infinite path the resulting finite successor map visits only cycles, and their lengths are at most $k$.

Consequently each strongly connected component containing a directed cycle is a simple cycle. Two different choices of an internal edge at one vertex would give different first-return walks and arbitrarily many distinct bi-infinite continuations. Moreover a path cannot run from one such component to a different cyclic component. It could then be extended indefinitely along the first cycle in the past and the second in the future, giving a nonperiodic path. The bits of a bi-infinite path determine its sequence of vertices by taking length-$`k`$ blocks, so periodicity of the bits gives periodicity of the path.

For the cyclic components of lengths $\ell$ form the polynomial over $\mathbb F_2$

~~~math
 D(X)=\prod_{\rm cyclic\ components}(1+X^\ell),\qquad b=\deg D\le k .
~~~

Use $D=1$ for the empty product. The bound on $b$ follows because the cycles have disjoint vertex sets. On any contiguous part of a periodic word of period $\ell$, multiplication by $D$ kills the interior. More precisely, encode the part by its polynomial, starting at exponent zero and putting zero bits beyond its ends. Since $1+X^\ell$ divides $D$, only the first and last $b$ boundary positions can contribute to the product. This follows by extending the part periodically to both sides and comparing its convolution there. The estimate of $2b$ positions also holds when the part is shorter than $b$.

Write $W(X)$ for the polynomial of the $h$ bits. Delete the at most $e$ disallowed starting positions in the list of length-$`k`$ windows. This leaves at most $e+1$ contiguous paths in the graph. Record the first bit of each window. A path has a cyclic stretch and transient prefix and suffix of combined length at most $k$, with the cyclic stretch possibly empty. Each transient vertex is visited once. The two transient pieces contribute at most $k+2b$ sites to the product with $D$, and the cyclic stretch at most $2b$. Each deleted site contributes at most $b+1$. Append the final $k-1$ bits, costing at most $k-1+b$. Adding these bounds gives

~~~math
                  \mathop{\mathrm{wt}}(DW)\le 7k(e+1),
~~~

where weight counts nonzero coefficients. Over $\mathbb F_2$ the polynomial $D$ is reciprocal. If $c$ is the middle parity, the full mask is $\overline P=W+cX^h+X^{2h}W(1/X)$. The reflected piece of $D\overline P$ has the same weight as $DW$. The middle costs at most $b+1$. Hence the nonzero polynomial $S=D\overline P$ satisfies

~~~math
             \mathop{\mathrm{wt}}(S)\le K=16k(e+1),\qquad
             \deg S\le d+k\le2d,\qquad \overline P\mid S.           \tag{3}
~~~

If $h<k$, simply take $S=\overline P$, which has at most $2k$ terms. Every step in (3) uses finite binary arithmetic.

## A rational margin and the remaining coefficient patterns

Use the sparse modular multiple bound with full gcd degree, exponent span at most $2d$ and term count at most $K$. Set

~~~math
 t=128K^2,\qquad L=4(K-1)t,\qquad U=\binom{L+K-1}{K-1},\qquad
 \delta(k,e)=\frac{1}{512LU}.
~~~

The required comparison in that bound is $(t/2)\log 2\ge1+\log U$. Indeed $U\le[\exp(1)(512K^2+1)]^{K-1}\le(2048K^2)^{K-1}$, which gives $3U\le2^{64K^2}$ for $K\ge2$. The theorem gives $H=\log M(P)\ge\delta(k,e)$ and the Gram inequality gives $R(P)\ge\exp(2H)>1+2\delta(k,e)$. In particular, any finite set of choices of $(k,e)$ can be handled simultaneously by taking the smallest of the rational margins. [Sparse modular multiple theorem and its constants](../2026-12-13/a-uniform-fraction-from-a-sparse-polynomial-modulo-any-prime.md#finite-constants)

This yields an unconditional restriction on an unrestricted sequence with $H\to0$. For **every fixed $k$**, count the starting sites outside its $k$ most frequent length-$`k`$ blocks. This number must tend to infinity. Quantitatively, writing that number as $e$, the displayed constants give $\log(1/H)\le C k(e+1)\log(2k(e+1))$ with an absolute $C$. Thus even the $(k+1)$-st most frequent block occurs unboundedly often along such a sequence, because at most $2^k-k$ different blocks share the discarded sites. Proving a bounded choice of $k,e$ that covers all sufficiently small-measure inputs would suffice for the full degree cutoff. The arithmetic estimates here give the restriction on a possible counterexample.

## A generating-function certificate from a grammar

There is another finite description that can remove an infinite tail. Fix $1<T<2$ and let $\mathcal L_T$ contain the half words of the admissible polynomials with $M(P)<T$. Its number of words of length $h$ is subexponential in $h$ by the bounded-measure polynomial count. **If an exact context-free grammar for $\mathcal L_T$ is supplied and proved correct, the full uniform gap follows effectively.** A grammar for any subexponential language containing $\mathcal L_T$ suffices as well. [Bounded-measure census](../2026-12-11/counting-bounded-mahler-polynomials-by-sampling-the-exterior-factors.md)

Bridson and Gilman prove that a subexponential context-free language is contained in $`u_1^*\cdots u_r^*`$ for a finite list of nonempty words. From the grammar one can find such a list by enumeration. For each proposal, intersect the grammar with the regular complement of the proposed expression and test the resulting grammar for emptiness. The boundedness theorem guarantees termination. Thus each half word consists of at most $r$ repeated-word blocks, of arbitrary lengths. With $D(X)=\prod_{i=1}^r(1+X^{|u_i|})$ and $b=\deg D$, the boundary calculation gives at most $2rb$ nonzero coefficients in $DW$, and at most $4rb+b+1$ in $D\overline P$. Its degree is at most $(1+b)d$. An empty language gives the gap $T$ directly. Otherwise one can take a nonempty bounding list. The sparse modular theorem with these finite parameters gives an explicit bound $M(P)\ge e^{\delta'}$ on the covered inputs. All others on the admissible list already have $M(P)\ge T$. If coverage begins only beyond a specified degree, the finitely many earlier lists can be checked by their exact Gram ratios. [Bridson and Gilman, *Context-Free Languages of Sub-Exponential Growth*](https://people.maths.ox.ac.uk/bridson/papers/CFpoly/)

Knowing only the asymptotics of the **number** of words cannot give this conclusion. For example, take the prefix of length $h$ of the binary indicator of the squares, for every $h\ge0$. Its counting generating function is exactly $1/(1-z)$. For every fixed nonzero binary $D$, the weight of $DW$ tends to infinity, because sufficiently late consecutive squares differ by more than $\deg D$ and each gives a disjoint copy of $D$. This is a word example. It explains why an all-degree grammar for the arithmetic patterns would add information beyond their counts. Such a grammar for the unrestricted candidates remains open.

## An explicit dense family

Take $w=(10)^n(110)^n$ in order of increasing exponent, $n\ge1$, and allow either middle bit. The degree is $10n$ and the half has $3n$ ones. The grammar has one word at each positive length divisible by five, with length generating function $z^5/(1-z^5)$. Here the multiplier $D=1+X+X^3+X^4$ works in every degree. With $h=5n$, summing the two geometric series gives

~~~math
 DW=1+X+X^2+X^{2n+1}+X^h(1+X^2).
~~~

After reflection the four exterior terms occur in pairs. The two central terms are $X^h(1+X^4)$ or $X^h(X+X^3)$ according to the middle bit. They are all distinct, giving exactly ten terms in $D\overline P$ and degree $d+4\le2d$. With $K=10$ one can use $t=256$, $L=9216$ and $U=\binom{9225}{9}$, since $2^{128}>3U$. Every admissible lift in this family satisfies the single all-degree rational inequality

~~~math
 R(P)>1+\frac{2}{6266880871027449973364913055845580800}.
~~~

In fact any half word starting with one and either middle bit has an admissible lift in every even degree $d\ge8$ of the corresponding length. Choose reciprocal integer coefficients with the specified parities and congruent to those of $(X-1)^d$ modulo three. Choose $a_1=a_{d-1}$ in $[-106,-101]$, with leading and constant coefficients one. For the other inner pairs choose representatives of magnitude at most nine. For the middle coefficient impose also $P(1)\equiv3\pmod9$, using its three choices modulo 18 of the required residues modulo six. The middle coefficient can still be chosen of magnitude at most nine. Then $P(X+1)$ is Eisenstein at three. On $|X|=2$, the term $a_{d-1}X^{d-1}$ dominates the sum of all others, whose magnitude is at most $2^d+9(2^{d-1}-1)+212+1$. Rouché's theorem gives exactly one root outside that circle. The roots are therefore nontorsion. If a pair of distinct roots had torsion quotient, a Galois automorphism taking the first to this exterior root would take the other to a second root of the same modulus. All the coefficients satisfy the required bound $2^{d+1}$. These explicit lifts verify nonemptiness. The margin applies to all admissible lifts of the parity patterns, regardless of their integer coefficient sizes.
