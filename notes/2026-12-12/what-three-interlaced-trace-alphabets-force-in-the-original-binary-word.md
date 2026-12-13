# What three interlaced trace alphabets force in the original binary word

Let $y$ be a nontorsion reciprocal algebraic unit of degree $d$ and let $H=\ln M(y)$. Write $S_n(y)$ for the ordinary binary sums of its first $n$ powers, $t=y+y^{-1}$ and $F=\mathbb Q(t)$. For integers $q\ge3$ and $r\ge1$ use the trace alphabet
```math
 A=A_r(y^q)=
   \left\{\sum_{h=1}^r e_h(y^{qh}+y^{-qh}): e_h\in\{0,1\}\right\}\subset F.
```
With $N=2qr+q$, the following are exact lower bounds on the number of ordinary sums:
```math
        |S_N(y)|\ge |A|\max(|A-A|,|A+tA|).                              \tag{1}
```
In particular the growth of one trace set under multiplication by $t$ contributes to the original support. Write $e=[\mathbb Q(y):\mathbb Q(y^q)]$, $d'=d/e$ and $D=d'/2$. If $r\ge d'$ and $k=\lfloor r/d'\rfloor$, then already at this finite width
```math
 \frac{|S_N(y)|}{|A|^2}\ge
  \max\left\{(3/2)^D,\;2^D |A|^{-1/k}\right\}.                          \tag{2}
```
For $q=3$ and $\mathbb Q(y^3)=\mathbb Q(y)$, on every sequence of reciprocal marks at the single-annulus cutoff with $H\to0$ this gives a factor $2^{d/2-o(d)}$ over the two independent trace alphabets. The finite test and transfer are detailed below. For comparison, the fixed-source limit of the trace support rate on its own is the ordinary rate at $y^q$. [Binary subset sums of reciprocal trace powers](../../solved-conjectures/research/lehmer-mahler-measure/binary-subset-sums-of-the-reciprocal-trace-powers.md)

## The determinant and the original positions

Put $a=qr$. For each $0\le i<q$, the two sites $a+i-qh,a+i+qh$ are available for every $1\le h\le r$. Use the two bits together, choosing either both or neither. Different $i$ use different residues modulo $q$, and within one residue all these pairs are disjoint. The resulting subset of the ordinary support, divided by the unit $y^a$, equals $\sum_{i=0}^{q-1}y^i A$. The relation $y^2=ty-1$, in the basis $1,y$ over $F$, sends the first three independent choices $a_0,a_1,a_2$ to
```math
                         (a_0-a_2,\;a_1+t a_2).
```
These are genuine coordinates since the nontrivial reciprocal involution fixes $F$ and exchanges $y$ with $y^{-1}$. For every second coordinate occurring, fix its last two inputs and vary the first over all of $A$. For every first coordinate occurring, fix the first and last inputs and vary the middle one. This proves (1). The construction works for every reciprocal signature.

## Parity classes in a binary sumset

Let $A$ be the subset sums of a finite list in a torsion-free abelian group. It generates a free abelian group $L$ of rank $D$. The set $A-A$ is the translate of $A+A$ by the negative sum of the entire list. Select $D$ generators that form a basis modulo $2L$. For each subset $J$ of this basis, in $A+A$ use one copy of the bit at each index of $J$, and two equal copies of every retained bit on the remaining indices. This gives a translate of the dilation by two of the support after deleting $J$, inside a distinct coset of $2L$ for every $J$. That support has at least $2^{-|J|}|A|$ values. Summing gives $|A-A|\ge(3/2)^D|A|$.

If the list can be partitioned into $k$ blocks each generating $L/2L$, a second bound is
```math
                           |A-A|\ge 2^D |A|^{1-1/k}.                      \tag{3}
```
Choose for every $a\in A$ its lexicographically first representing binary word, in a fixed order of all positions. Its restriction to any sublist is again the lexicographically first representative of its subtotal, since replacement by a smaller word would decrease the full word. A uniform choice of these representatives has entropy $\ln|A|$. The sum of the entropies of its projections deleting each block is at least $(k-1)\ln |A|$, by the chain rule and conditioning. If $A_j$ is the support after deleting block $j$, its projected entropy is at most $\ln|A_j|$ by the representative property. Some $|A_j|\ge|A|^{1-1/k}$. In the deleted block select one syndrome representative for each element of $L/2L$, using only those sites in one copy. Double any chosen element of $A_j$ on all other sites. Distinct syndromes give disjoint translates of the dilated set $`\{2a:a\in A_j\}`$, proving (3). For $k=1$ the same argument uses the empty outside support.

For the trace list put $\beta=y^q$, $s=\beta+\beta^{-1}$, and $C_h=\beta^h+\beta^{-h}$. Its two-sided sequence satisfies the reversible integral recurrence from the degree-$`d'`$ minimal polynomial of $\beta$, since $\beta^{-1}$ is also a conjugate. Its constant coefficient is a unit. Every $d'$ consecutive entries therefore generate the same additive lattice $L$ as the whole infinite sequence, even for a block starting at a positive index. The dimension of $L$ over $\mathbb Q$ is $D$ since it contains $C_0=2$ and the monic Chebyshev polynomials in $s$ of degrees $1,\ldots,D-1$. Indeed $\mathbb Q(s)$ has degree $D$ since inversion is a nontrivial involution of the field of $\beta$, which is quadratic over $\mathbb Q(s)$. Distribute leftover indices among $k$ full blocks and apply (3). This proves (2).

## Finite consequences at the low-energy cutoff

Take $n=\lfloor\log_2p\rfloor$, $b=e^{-\sqrt n}$, and $x\in\mathbb F_p^\times$ of order greater than $p^{1/3}$. Suppose the number of $h$ with $b/2<\sum_{i<n}\sin^2(\pi h x^i/p)\le b$ is at least $p^{9/16}$. The cutoff inverse supplies the nontorsion native unit $y$, with $d\le0.62\sqrt n$ and $H\le(7/16)\ln2+o(1)$. In particular binary partitions up to width $n$ transfer exactly: a nonzero native binary difference has nonzero integral norm of size at most $n^d e^{nH}<p$. Along the hard case we assume reciprocity and $\mathbb Q(y^3)=\mathbb Q(y)$; a power-primitive reciprocal unit satisfies both assumptions. Take $q=3$, $r=\lfloor (n-3)/6\rfloor$. The reduction of the measured trace set $A$ is injective, since after multiplication by $y^{3r}$ each pattern is an ordinary binary word. The same reduction sends $A+tA$ onto $A_p+(x+x^{-1})A_p$, where $A_p=A_r(x^3)$. The useful inequalities in (1) and (2) therefore hold with the original prime support and the indicated prime-field sets. [Single-annulus inverse](how-often-one-multiplicative-step-leaves-a-low-energy-spectral-set.md#the-sharp-constant-using-only-one-nonzero-annulus)

For $\beta=y^q$, each fiber of the trace on $\beta S_r(\beta)$ has at most $(2r+1)^D$ elements. A difference of two members of one fiber is both a signed sum of the positive powers and the negative of the sum of the inverse powers with the same signs. At every embedding its absolute value is at most $r$. In the $D$-dimensional negative eigenspace of inversion distinct points have normalized Euclidean separation at least one by the integer norm. Packing balls of radius $1/2$ gives the bound. The small-measure ordinary growth estimate gives $\ln |S_r(\beta)|\ge rH_\beta(1-Ce^{-c/H_\beta})$ for $H_\beta=\ln M(\beta)=qH/e$ sufficiently small. It holds at finite width by submultiplicativity from the native limiting bound. The upper bound by the embedding box is $\ln |S_r(\beta)|\le rH_\beta+O(d'\ln(2r))$. Thus for these finite marks with $q=3$ one has
```math
 \ln |A_p|\ge 3rH(1-Ce^{-c/(3H)})-\tfrac d2\ln(2r+1),\qquad
 \ln |A_p|\le 3rH+O(d\ln(2r)).
```
The lower estimate also follows by applying the native collision bound and Cauchy–Schwarz. [Native pressure bound, equation (6)](../../solved-conjectures/research/lehmer-mahler-measure/the-entropy-of-slow-modes-at-reductions-of-an-algebraic-unit.md#a-relative-error-bound-independent-of-the-degree) · [Trace fiber packing](../../solved-conjectures/research/lehmer-mahler-measure/binary-subset-sums-of-the-reciprocal-trace-powers.md#how-many-native-sums-have-one-trace)

Consequently, along any such sequence with $H\to0$,
```math
 |S_n(x)|\ge |A_p|^2\, 2^{d/2-o(d)},\qquad
 \ln\frac{\max(|A_p-A_p|,|A_p+(x+x^{-1})A_p|)}{|A_p|}
             \le CnH e^{-c/(3H)}+O(d\ln(2n)).                          \tag{4}
```
For the first bound $\ln |A|/k=O(dH+d^2\ln(2n)/n)=o(d)$ in (2). For the second insert the lower trace bound in (1), using the box estimate $\ln |S_n(x)|\le nH+O(d\ln(2n))$. This gives a finite test: a fixed power gain $|A_p+(x+x^{-1})A_p|\ge |A_p|^{1+\eta}$, $\eta>0$, forces $\ln |S_n(x)|\ge c_\eta n$ for all sufficiently large marks under the stated field hypotheses. Otherwise the ordinary native lower bound forces $H\to0$ along a contradicting sequence. The degree bound and Dobrowolski imply $d\ln(2n)/(nH)\to0$, so the lower bound on $\ln|A_p|$ is $(1/2-o(1))nH$, contradicting (4). The dimension gain in the first half of (4) is uniform, but its logarithm need not be a positive fraction of $n$.

## More centers when the native field is fixed

For $q=2m$ with $m\ge2$ put $B=A+yA$. Its size is exactly $|A|^2$ by the two coordinates over $F$. The $q$ original residue classes realize $\sum_{j=0}^{m-1}(y^2)^jB$. Conlon and Lim's theorem on sums of algebraic dilates gives
```math
 \liminf_{r\to\infty}\frac{|S_{2qr+q}(y)|}{|A_r(y^q)|^2}
 \ge
 \prod_{\sigma:\mathbb Q(y^2)\hookrightarrow\mathbb C}
   \left(\sum_{j=0}^{m-1}|\sigma(y^2)|^j\right)
 \ge m^{[\mathbb Q(y^2):\mathbb Q]}.                                    \tag{5}
```
The dilates are algebraic integers and generate $\mathbb Q(y^2)$; thus their constant is the displayed embedding product. The last inequality is AM–GM at each place and the product formula for the unit. The input size tends to infinity by the trace fiber estimate at fixed $y$. At a power-primitive source the last power of $m$ is exactly $d$. The large-set error in the theorem may depend on the field and the number of centers. Formula (2) supplies the finite-width dimension gain used in (4). [Conlon and Lim, Theorem 1.2](https://arxiv.org/html/2508.18586v1#S1.Thmtheorem2)

## A finite check at the Lehmer polynomial

Let $y>1$ be the Salem root of $P(T)=T^{10}+T^9-T^7-T^6-T^5-T^4-T^3+T+1$. Take
```math
 p=170141183460469231731687303715884105793,\qquad
 x=131692519394786168301029779422555106685.
```
Integer primality and multiplicative-order computations give $P(x)=0\bmod p$ and $\mathop{\rm ord}_p(x)=p-1$. At $q=3,r=8$ the construction occupies 51 sites. The counts in the prime field are
```math
 |A_p|=256,\qquad |A_p-A_p|=5697,\qquad
 |A_p+(x+x^{-1})A_p|=24724.
```
For reproduction, start with $`A_0=\{0\}`$. At step $h$ adjoin to $A_{h-1}$ its translate by $x^{3h}+x^{-3h}$ modulo $p$. At the end count all differences and all $v+(x+x^{-1})w$ for $v,w\in A_8$. The same integer counts follow in the trace order by using $t^5+t^4-5t^3-5t^2+4t+3=0$ and iterating $C_{h+1}=(t^3-3t)C_h-C_{h-1}$ from $2,t^3-3t$. Every native signed difference at length 51 has absolute norm bounded by $51^{10}M(y)^{50}<51^{10}2^{50}<p$. Thus (1) certifies at least $256\cdot24724=6329344$ distinct ordinary sums on these 51 sites. The two independent alphabets alone give $65536$.
