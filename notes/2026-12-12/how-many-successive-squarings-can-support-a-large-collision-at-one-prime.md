# How many successive squarings can support a large collision at one prime

Let $n=\lceil\log_2p\rceil$ and $u_j=x^{2^j}\in\mathbb F_p^\times$. Take the difference $G$ of two independent fair binary polynomials of degree below $n$. Write $r=r_{p,k}(x)$ for the probability that $G(u_j)=0$ and $G(-u_j)\ne0$ at every $0\le j<k$.

Testing several short squaring chains gives a fixed power bound at **every** sufficiently large prime and every $x$ of order greater than $2n^2$. Set

```math
 b=\lceil3\log n\rceil,\qquad
 L=\left\lceil3\log_2\!\left(\frac{\log n}{\log\log n}\right)\right\rceil+2.
```

Use the same random difference at the labels $x^{a2^j}$ for $a=1,3,\ldots,2b-1$ and $0\le j<L$. Require positive agreement at all these labels. On more than half the chains require negative disagreement at every level $0\le j<L-1$, meaning $G(-x^{a2^j})\ne0$. The probability of this event is **at most $p^{-1/4}$**. The set of chains with negative disagreements may depend on the drawn pair. This uses $O(\log n\log\log n)$ evaluations, with largest exponent $O((\log n)^4/(\log\log n)^3)$. In particular the estimate applies when all positive and negative tests are prescribed on every chain.

With $b=\lceil25\log n\rceil$ and $L=\lceil\log_2((\log n)^4/(\log\log n)^3)\rceil+2$, the same event is **impossible for every pair of binary words**. The number of evaluations has the same asymptotic order, and the largest exponent is $O((\log n)^5/(\log\log n)^3)$.

There are absolute constants $C,c>0$ with the following properties at every sufficiently large prime.

* If $`\mathop{\mathrm{ord}}_p x>2n^2`$, then at $k=\lfloor(\log_2 n)/2\rfloor$ one has $r\le\exp(-cn/\log\log n)$.
* At $k=\lceil C\log n\log\log n\rceil$, one has $r\le p^{-1/4}$ at every eligible mark of even order. At eligible marks of odd order, the same bound holds whenever the first $k$ labels are distinct. Thus at each individual prime all remaining candidates lie in the union of the root sets of $T^{2^j-1}-1$ for $1\le j<k$, comprising fewer than $2^k=p^{o(1)}$ elements. The estimate also holds without eligibility if the first $k$ labels are distinct and $`\varphi(\mathop{\mathrm{ord}}_p u_j)>n`$ for all $j<k$.
* At the shorter depth $k=\lceil3\log_2(\log n/\log\log n)\rceil+C_0$, with $C_0$ sufficiently large, every eligible $x$ satisfies $r\le\exp(-c n\log\log n/\log n)$. Among the eligible marks with $r>p^{-1/4}$, the ordinary support at $x$ has size at least $\exp(c n\log\log n/\log n)$.

Here and below eligibility means $`\mathop{\mathrm{ord}}_p x>2n^2`$. The last conclusion restricts the ordinary support of any mark exceptional for the shorter-depth power bound. For the ordinary support without this condition, the existing every-prime lower bound for its natural logarithm is $(9/4-o(1))n(\log\log n/\log n)^3$. [The signed collision statistic](counting-one-binary-collision-through-successive-squarings.md) · [The existing ordinary support bound](../../solved-conjectures/research/lehmer-mahler-measure/effective-degree-and-the-number-of-small-supports-for-growing-digit-alphabets.md#the-effective-degree-in-the-lower-bound)

## The degree and the unmarked residue positions

Suppose $k\le n/4$, the $u_j$ are distinct and all their orders have totient greater than $n$. We shall prove that $r>p^{-1/4}$ forces

```math
       k\le C_1(1+\delta\log n)\log\log n,\qquad
       \delta=-\frac{\log r}{n}.                                      \tag{1}
```

Let $L_t$ be the lattice of integer words of width $t$ evaluating to zero at all $u_j$. Its determinant is $p^k$ for $t\ge n$, by the Vandermonde matrix on the distinct labels. Put $B=2\sqrt n$. Let $V_t$ be the determinant-filtration subspace through all slopes at most $\log B$, $M_t=L_t\cap V_t$, $\pi_t$ the orthogonal projection off $V_t$, $\Gamma_t=\pi_t L_t$, and $b_t=\dim V_t^\perp$. In their respective spans both $`B M_t^*`$ and $\Gamma_t/B$ are weakly stable, so every nonzero sublattice has determinant at least one. The rank-one bound on $\Gamma_t$ is strictly greater than $B$ since the low cutoff includes equality. These properties follow equivalently by maximizing the rank among minimizers of $`\log\det M-(\log B)\mathop{\mathrm{rank}} M`$. [Determinant filtration and the padding maps](../../solved-conjectures/research/lehmer-mahler-measure/binary-growth-from-the-order-or-a-moving-rational-return.md#lifting-with-the-observed-atom)

Let $a_t$ be the largest atom of the joint evaluation of one width-$`t`$ fair word. All words of one width-$`n`$ fiber have the same $\pi_n$-projection since their differences have Euclidean norm at most $\sqrt n$. Conditioning on all positions except $b_n$ independent columns of $\pi_n$ bounds each projection atom by $2^{-b_n}$. Thus

```math
                    r\le a_n\le 2^{-b_n}.
```

Indeed the probability of positive agreement of two independent words is at most $a_n$. It follows that $b_n\le\delta n/\log2<n/4$. In particular $V_n\ne0$. Padding by zero at either end respects the low subspaces since the padding maps are isometric lattice maps; this is independent of the index $p^k$. Therefore $b_t$ is nonincreasing for $t\ge n$. By width $n+b_n$ it reaches zero or two consecutive ranks agree at a positive value. In the latter case $V_t=P\mathbb Q[T]_{<t-b_t}$ for a primitive integral $P$ of degree at most $b_t$, by the equality case for $\dim(V_t+TV_t)\ge1+\dim V_t$. At zero rank take $P=1$ and $V_t=\mathbb Q[T]_{<t}$. [Polynomial form at an equal pair of ranks](../../solved-conjectures/research/lehmer-mahler-measure/lifting-small-binary-supports-at-logarithmic-width-at-every-prime.md#following-the-congruence-lattice-as-the-word-grows)

At this width let $D_0=\det M_t$. We need the upper bound

```math
                       \log D_0\ll n+\delta n\log n.                   \tag{2}
```

To see it, put $J=\lceil\log_2 B\rceil$ and $Q=2^J$. For the uniform integer cube with digits through $Q-1$, the largest joint atom is at least $a_t^J$. The $J$ binary digit planes are independent and taking a most likely value on each proves the assertion. Also $a_t\ge a_n^2$ for $n\le t\le2n$, since the extra block has largest atom at least $a_n$ and scaling all its coordinates by $(u_j^n)_{j<k}$ is invertible.

The largest cube atom is at most $e^{O(t)}/D_0$. In fact let $\rho_B$ denote the Gaussian sum with weight $`e^{-\pi\|v\|^2/B^2}`$. Slicing a translate of $L_t$ by its $\Gamma_t$-projection and applying Poisson summation to the low fibers gives, for every real shift $z$,

```math
 \rho_B(L_t+z)\le
   \frac{B^{t-b_t}}{D_0}\,\rho_{1/B}(M_t^*)\,\rho_B(\Gamma_t)
   \le \frac{B^{t-b_t}}{D_0}(1-e^{-1/(2e)})^{-t}.
```

Shifted Gaussian sums are bounded by their values at zero shift. The second inequality is the explicit Gaussian-mass theorem on the two weakly stable lattices at unit width. Center at the middle of the digit cube. Every cube point has Gaussian weight at least $e^{-\pi t}$ because $Q\le2B$. Divide by $Q^t\ge B^t$ to get the claimed atom bound. Combining the two atom bounds gives (2) since $J=O(\log n)$ and $t\le2n$. [Letwin, Reis and Rothvoss, Corollary 4.4](https://arxiv.org/pdf/2610.29238#page=19)

If $l$ of the $u_j$ fail to be roots of $P$ modulo $p$, evaluation of $P,TP,\ldots,T^{t-b_t-1}P$ on those labels has rank $l$ over $\mathbb F_p$. This follows by Vandermonde and $t-b_t\ge n-b_n>k$. All these shifts belong to the integral saturation $V_t\cap\mathbb Z^t$. Thus $M_t$ has index at least $p^l$ in that saturation, which has covolume at least one by integrality of exterior coordinates. By (2),

```math
                            l\ll 1+\delta\log n.                       \tag{3}
```

At zero rank all $k$ labels are unmarked and this already gives (1).

## Joining adjacent roots by an integer squaring

At a positive plateau every successful signed difference belongs to $V_t$, by the same $\sqrt n$ norm bound as at width $n$. It is divisible by $P$ in $\mathbb Q[T]$. Since $r>0$ there is a nonzero such difference. After normalizing the sign and removing any initial power of $T$ from $P$, we get a monic integral polynomial with unit constant coefficient, still denoted $P$, which divides every successful difference integrally. The normalization preserves all marked nonzero labels, and $d=\deg P\le b_n$. If $P=1$, (3) still proves (1).

The native binary atom bound for an arbitrary monic unit polynomial gives $r\le\exp[-nI(\log M(P))]$, where $I$ is increasing and $I(\log2)>(\log2)/4$. Thus $M(P)<2$. Put $`A=\mathop{\mathrm{rad}}P`$, let $A_2$ be the squarefree polynomial on the squares of the roots of $A$, and form the monic least common multiple $C(T)$ of $A$ and $A_2$ over $\mathbb Q$. This is a squarefree integral polynomial with degree $D\le2d$ and $M(C)\le M(P)^3<8$. [Native atom bound](../../solved-conjectures/research/lehmer-mahler-measure/the-sharp-lehmer-bound-and-signed-polynomial-gcds.md#a-bound-on-the-largest-binary-word-fiber)

The number of *distinct* labels that are multiple roots of $C$ modulo $p$ is at most $`v_p(\mathop{\mathrm{disc}}C)`$. Indeed multiplication by $C'$ on the power basis of $\mathbb Z[T]/C$ has determinant equal up to sign to the discriminant. Modulo $p$ its cokernel maps onto one independent residue coordinate per multiple root. Hadamard on the Vandermonde matrix gives $`|\mathop{\mathrm{disc}} C|\le D^D M(C)^{2D-2}`$. Hence the number of such labels is $O(d\log(2n)/n)=O(\delta\log n)$.

Discard them as well as the $l$ unmarked labels. At a retained label $u_j$ exactly one irreducible factor $P_j$ of $A$ vanishes modulo $p$. Its squared roots form the roots of another irreducible polynomial after multiplicities are removed, which is a factor of $A_2$. This factor vanishes at $u_j^2$. If $u_{j+1}$ is retained, simplicity in $C\bmod p$ implies that this factor equals $P_{j+1}$ over $\mathbb Q$. Moreover $P_j$ does not vanish at $-u_j$ modulo $p$, because it divides any one successful difference and that difference is nonzero at $-u_j$. A root $\alpha$ of $P_j$ therefore cannot be conjugate to $-\alpha$. Otherwise its monic minimal polynomial would be invariant up to sign under $T\mapsto -T$, sending every nonzero modular root to its negative. It follows that $\mathbb Q(\alpha)=\mathbb Q(\alpha^2)$, so the log Mahler measure doubles from $P_j$ to $P_{j+1}$.

Every retained factor is nontorsion. A cyclotomic conductor must be a multiple of the order of its reduction, and hence its degree would be at least $`\varphi(\mathop{\mathrm{ord}}_p u_j)>n`$. By Dobrowolski the initial log measure on each run of retained labels is at least $c_2(\log\log n/\log n)^3$, covering bounded degrees by finiteness. The strictly doubling measures in the run come from distinct factors of $P$, whose total log measure is less than $\log2$. Every run thus has length $O(\log\log n)$. There are at most one more runs than discarded labels, and (3) bounds the latter number by $O(1+\delta\log n)$. This proves (1). [Dobrowolski's bound](https://doi.org/10.4064/aa-34-4-391-401)

For the first conclusion, $2^k\le\sqrt n$ ensures all the indicated labels are distinct and have order greater than $n^{3/2}$. Their totients exceed $n$ at large $n$, for instance by $\varphi(r)\gg r^{3/4}$, seen by bounding $(1-1/\ell)^{-1}\le\ell^{1/4}$ outside finitely many primes. Then (1) forces $\delta\gg1/\log\log n$ if $r>p^{-1/4}$, and the other case is immediate. For the longer depth $\delta<(\log2)/4$ in (1), so that depth is impossible for sufficiently large absolute $C$ under the distinctness and totient conditions. Eligible odd orders exceed $2n^2$ and are unchanged by squaring; their totients exceed $n$ by $\varphi(m)\ge\sqrt{m/2}$. A repetition on the orbit of such an $x$ gives $x^{2^j-1}=1$ for some $1\le j<k$. The union has fewer than $2^k$ roots.

For even order, write $`\mathop{\mathrm{ord}}_p x=2^a m`$ with $m$ odd and $a\ge1$. Put $`b=\mathop{\mathrm{ord}}_m(2)`$ if $m>1$ and $b=1$ otherwise. A repetition is possible only inside the odd-order cycle and includes the tested index $a-1+b$. Since $2^b-1$ is an odd multiple of $m$, one has $u_{a-1+b}=-u_{a-1}$. Then the positive and negative requirements contradict one another. It remains to consider distinct labels. The only use of the totient hypothesis in (1) was to exclude cyclotomic factors on retained runs. For these even-order inputs one may instead discard the single additional position $a-1$ if present. Any cyclotomic factor of $P$ has conductor $v\le2n^2<p$ since $\varphi(v)\le d\le n$. Its reduced roots have exact order $v$. For $j<a-1$, the order of $u_j$ is divisible by four, so $-u_j$ has that same order. A cyclotomic factor marked there would force the excluded negative equality. For $j\ge a$, a cyclotomic factor would have conductor $m$. But $-u_{a-1}$ also has order $m$, contradicting its negative test. Thus every remaining retained factor is nontorsion. The extra index is absorbed in (3), and (1) holds at distinct even-order marks as well.

## Parallel chains at every eligible mark

Take $b,L$ as in the introduction. The exponents $a2^j$ are all distinct by uniqueness of their odd parts. The largest is at most $(2b-1)2^{L-1}\ll(\log n)^4/(\log\log n)^3$. Thus the labels are distinct in the field for $`\mathop{\mathrm{ord}}_p x>2n^2`$. Each has order at least $`\mathop{\mathrm{ord}}_p x/((2b-1)2^{L-1})>n^{3/2}`$ for sufficiently large $n$. Its totient exceeds $n$ by the elementary lower bound used above. There are $bL=o(n)$ labels.

Suppose the event in the introduction has probability $`r_*>p^{-1/4}`$. Apply the simultaneous lattice at its $bL$ positive labels. The argument through (3) used only distinctness, the upper bound $bL\le n/4$, and $`r_*`$ being bounded by the positive collision probability. It gives a polynomial $P$ dividing every successful difference. When $P$ has positive degree the native atom bound gives $M(P)<2$. When the rank has vanished take $P=1$ as above. With $B=2\sqrt n$, $J=\lceil\log_2 B\rceil$, and $K=(1-e^{-1/(2e)})^{-1}$, the actual bounds in (2) give

```math
  l\log p\le(\pi+\log K)t+2J(-\log r_*),\qquad
  l\le \frac{\log n}{4\log2}+O(1).
```

Indeed $t\le n+b_n\le5n/4$, $`-\log r_*<(\log p)/4`$ and $J\le2+(\log n)/(2\log2)$. In particular $P=1$ is impossible as that would leave all $bL$ labels unmarked. For the squarefree union $C$ of its factors and their squares, $D=\deg C\le2d\le2b_n\le(\log p)/(2\log2)$ and $M(C)<8$. The discriminant argument therefore bounds the number $v$ of labels which are multiple roots of $C\bmod p$ by

```math
 v\le\frac{D\log D+(2D-2)\log8}{\log p}
       \le\frac{\log n}{2\log2}+O(1).
```

Hence at most $l+v\le(3/(4\log2))\log n+O(1)$ chains contain an unmarked label or a multiple root. This is less than $b/2$ for all sufficiently large $n$. Choose one successful difference. More than half of its chains meet the negative condition, so at least one of them also has every label marked and simple. Along this entire chain the irreducible factors of $P$ are linked by native squaring. Each of its first $L-1$ negative disagreements forces equality of the power fields in the next step, as in the proof of (1). All $L$ factors are nontorsion by the order condition. Their log measures double at every step and are therefore distinct.

If $h$ is the first log measure, Voutier gives $h\ge\frac14(\log\log n/\log n)^3$ for sufficiently large $n$ uniformly in this degree range. Indeed the function $\log\log d/\log d$ decreases for $d>e^e$, and the remaining bounded degrees with measure at most two have a positive nontorsion minimum by coefficient bounds. The product of the $L$ distinct factors divides $P$. Its log measure is at least

```math
       (2^L-1)h\ge 1-\tfrac14(\log\log n/\log n)^3>\log2,
```

contradicting $M(P)<2$. This proves the stated probability bound. For a fixed integer $h_0\ge0$, one may add $h_0$ levels and allow up to $h_0$ missing negative disagreements among the internal links of each qualifying chain. On an intact chain the log measure at a square is either the old measure or twice it, according to the degree drop. Each of the at least $L-1$ separated links forces a doubling, so the initial factor and the factors immediately following those doublings still have distinct measures with the same geometric lower bound. [Voutier's explicit height inequality](https://arxiv.org/abs/1211.3110)

### An impossible event at a greater depth

For the second parallel family set $b=\lceil25\log n\rceil$ and $L=\lceil\log_2((\log n)^4/(\log\log n)^3)\rceil+2$. Its labels are still distinct and all have orders with totients greater than $n$, by the same exponent bound with one extra factor $\log n$. Suppose one difference meets the stated tests. It is nonzero. After removing an initial monomial and normalizing its sign, take $P$ equal to this difference itself. All positive labels are now marked. Moreover $\deg P<n$ and $`M(P)\le\|P\|_2\le\sqrt n`$ by Jensen and Parseval. Form the squarefree union $C$ as above. Its degree is at most $2n$ and $\log M(C)\le(3/2)\log n$. The number of nonsimple labels is therefore at most

```math
 \frac{2n\log(2n)+6n\log n}{\log p}
          \le \left(\frac8{\log2}+o(1)\right)\log n < b/2 .
```

An intact negative-disagreement chain again has $L$ distinct native factors with total log measure at least $(2^L-1)\frac14(\log\log n/\log n)^3$. This exceeds $\frac12\log n$ for all sufficiently large $n$, contradicting the measure bound for $P$. Bounded-degree nontorsion units also meet the Voutier floor for large $n$: those with measure below two form a finite set at each bounded degree, and all others already have log measure at least $\log2$.

## The shorter test on every mark with slow ordinary sums

Put $E=-\log\max_z\Pr(F(x)=z)$ for a single fair ordinary word. Trivially $r\le e^{-E}$. We prove that if $E\le c_3n\log\log n/\log n$, for a sufficiently small absolute $c_3$, then $r\le p^{-1/4}$ at the shorter depth of the third assertion. The observed-atom inverse theorem produces a marked nontorsion algebraic unit $\alpha$ of degree $d\ll E/\log(2+n/E)$ and log measure $H\ll E/n$. Thus $d\log n\le n(\log2)/4$ by decreasing $c_3$, and $H=o(1)$. [Degree and measure at the observed atom, equation (3)](../../solved-conjectures/research/lehmer-mahler-measure/binary-growth-from-the-order-or-a-moving-rational-return.md#lifting-with-the-observed-atom)

At every $j$ with $2^jH\le v=(\log2)/2$, any signed word of degree below $n$ vanishing at $u_j$ must vanish at $\alpha^{2^j}$. A nonzero value there would have norm divisible by $p$ and absolute norm at most $n^d\exp[(n-1)2^jH]<p$. Choose $`j_*`$ largest with $`2^{j_*}H\le v`$. Then $`j_*<k`$ by Dobrowolski and the choice of $C_0$. Any one successful difference ensures that none of these native points is conjugate to its negative, by reduction of its nonzero value at the negative point. Along this prefix all degrees are therefore stable. The positive minimal polynomials have distinct measures, and their product, of log measure $`(2^{j_*+1}-1)H>v-H`$, divides every successful difference. Consequently $r\le\exp[-nI(v-H)]$. Since $I(t)\ge(1-e^{-2t})/2$ and $H=o(1)$, this is at most $\exp[-(1/4-o(1))n]<p^{-1/4}$ for large $p$. The case of no successful difference is immediate. For $E$ above the cutoff use $r\le e^{-E}$ and $\log|S_n(x)|\ge E$. This proves the third assertion.
