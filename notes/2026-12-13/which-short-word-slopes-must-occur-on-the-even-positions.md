# Which short-word slopes must occur on the even positions

For a prime $p$ put $n=\lceil\log_2p\rceil$ and $a=\lfloor\log_2 n\rfloor$. An eligible $x$ has multiplicative order at least $n$. For $a\ge2$ put $m=\lfloor a/2\rfloor$, $N=2m$ and $t=\max(2,\lfloor 49N/50\rfloor)$. Let $B$ consist of the ordinary subset sums on $1,x^2,\ldots,x^{2m-2}$. Define
```math
 D=B-B,\qquad C=\left\{\sum_{j\lt t}e_jx^j:e_j\in\{-1,0,1\}\right\},
 \qquad Q(U)=\{u/v:u,v\in U\setminus\{0\}\}.
```
The open problem at this specified numerical threshold is whether, for all sufficiently large primes and every eligible multiplier,
```math
               3^m|B|\ge4^m\qquad\text{or}\qquad Q(C)\not\subseteq Q(D).     \tag{1}
```
The second alternative asks for one slope of two short signed sums which cannot be represented using the even positions alone. Both sets are computed in the additive and multiplicative groups of the given prime field. The bound $t\ge2$ ensures that $x$ is among the slopes tested.

Test (1) holds at every eligible input with $2\le a\le827$. One failure at any larger width would produce a reciprocal algebraic unit of primitive degree at least 56 and multiplicative Mahler measure strictly below $1.156$. Universal success would give $M(u)\ge\sqrt{4/3}$ for every nontorsion algebraic unit $u$, and hence a uniform positive fraction of the original power positions with distinct subset sums. The estimates below concern all signed words in the specified range simultaneously, including pairs chosen after seeing $x$. [From a uniform measure bound to original positions](how-many-original-power-positions-survive-deleting-disjoint-signed-returns.md)

## Exact quantifiers at stride two

The following are equivalent.

1. Every eligible input of width at least two satisfies (1).
2. At all sufficiently large primes in a set of relative density one, every $x$ of odd squarefree order greater than $\sqrt p$ satisfies (1).
3. Every nontorsion algebraic unit $\alpha$ with $\mathbb Q(\alpha)=\mathbb Q(\alpha^2)$ has $G(\alpha^2)\ge\ln(4/3)$, where $G(z)=\lim_m m^{-1}\ln|\Sigma_m(z)|$ and $\Sigma_m$ denotes ordinary subset sums.

Suppose (1) fails. The slope $x$ in $Q(C)$ has a representation $d_2/d_1$ with nonzero $d_1,d_2\in D$. Thus $xd_1=d_2$ gives a binary collision on the original powers. The short-prefix transfer gives a nontorsion unit $\alpha$ preserving the complete binary partition through width $a$. Nonvanishing of $d_1$ survives lifting, so this particular equality puts $\alpha$ in $\mathbb Q(\alpha^2)$. The lifted denominator has $|B|<(4/3)^m$. By submultiplicativity $G(\alpha^2)=\inf_b b^{-1}\ln|\Sigma_b(\alpha^2)|<\ln(4/3)$. This proves that item 3 implies item 1. In fact replacing the second alternative in (1) by the single test $x\notin Q(D)$ gives the same three universal statements. Any finite failure of that simpler test produces the same witness for item 3. Its finite range therefore also extends through width 827. [Signed transfer at every eligible prime](a-sparse-signed-span-for-every-power-when-the-weighted-rank-is-small.md#transfer-at-every-prime-for-the-prescribed-short-prefix)

## A common scalar for a whole list of short words

Fix a nontorsion unit $\alpha$, an integer $k\ge2$ and $\beta=\alpha^k$ generating $K=\mathbb Q(\alpha)$. Write $s=\ln M(\beta)=k\ln M(\alpha)$ and $g=G(\beta)$. Take $N=km$, $0\le\theta<1$ and $t=\max(2,\lfloor\theta N\rfloor)\le N$. Work first in $K$. For every fixed $q\ge2$ and every nonzero tuple $(c_1,\ldots,c_q)$ of signed words on the first $t$ powers of $\alpha$, put
```math
 L_m(c)=\#\{w\in K:c_iw\in \Sigma_m(\beta)-\Sigma_m(\beta)
                                  \text{ for every }i\}.
```
Uniformly over these tuples,
```math
        \ln L_m(c)\ \ge\ m\big(qg-(q-1+\theta)s\big)
                           -O_{\alpha,k,q}(\ln(2m)).                       \tag{2}
```
In particular an exponential supply of scalars follows whenever $qg>(q-1+\theta)s$. The length fraction $\theta$ is charged once for the entire tuple.

To see this let $\Lambda$ consist of the elements of the order $\mathbb Z[\alpha]$ with $|\sigma v|\le\max(1,|\sigma\alpha|^{N-t})$ in every embedding. The centered box has real volume a fixed positive constant times $\exp((N-t)\ln M(\alpha))$, counting a complex radius twice. Its number of order points is at least a fixed multiple of its volume. Indeed some translate of the half-sized box contains at least its mean number of lattice points. Subtracting any one of those points puts all resulting differences in the centered box. Therefore $\ln|\Lambda|\ge(1-\theta)ms-O_{\alpha,k}(1)$.

Write $B=\Sigma_m(\beta)$. For every $i$, every embedding of $B+c_i\Lambda$ is bounded in modulus by $(m+t)\max(1,|\sigma\alpha|^N)$. All values are in the same order. The number of order points in this larger box is $O_\alpha((m+t)^{[K:\mathbb Q]}e^{ms})$, by covering each lattice point with a fixed fundamental cell and enlarging the radii by a constant. Consider the map
```math
   (v,b_1,\ldots,b_q)\longmapsto (b_1+c_1v,\ldots,b_q+c_qv)
               \qquad(v\in\Lambda,\ b_i\in B).
```
Some fiber has size at least $|\Lambda||B|^q/\prod_i|B+c_i\Lambda|$. All its $v$ are distinct. Subtracting a fixed one gives that many distinct scalars whose products by every $c_i$ are in $B-B$. Now $|B|\ge e^{mg}$ at every width, proving (2). This improves the separate-image estimate for common denominators when the prescribed coefficients range over a growing word list. [Fixed field elements as simultaneous signed quotients](../../research/lehmer-mahler-measure/finite-signed-quotients-and-parity-fibers.md#common-denominators-at-a-single-width)

On the double-logarithmic prime schedule these scalars remain distinct after scalar reduction for fixed $\alpha$. Their differences lie in $\Lambda-\Lambda$ up to the common translation, so a nonzero difference has norm at most $2^{[K:\mathbb Q]}e^{ms}<p$ at all sufficiently large reducing primes. The factor $c_i$ and the words in $B$ reduce at the same place. Every tuple of modular short words comes from a native tuple by choosing its digit representatives. A nonzero modular coordinate ensures a nonzero native tuple. Thus the lower estimate applies simultaneously to every modular direction tested, with the same error bound.

At sources where binary sums occupy a fixed positive fraction of their embedding box, the count for a direction is given up to constant factors by its projective height. At such a source one may test signed words through $km-C$ positions with a fixed end margin $C$ depending on the source and $q$. [Height estimate and exact transfer of the count](projective-height-and-the-number-of-common-scalars-in-a-binary-difference-set.md)

## The rate margin and finite range

Put $\Theta(v)=\sum_{j\in\mathbb Z}e^{-vj^2}$ and
```math
             A_2(s)=\tfrac12\ln\frac{\Theta(1/2)}
                                      {\Theta(e^{4s}/2)} .
```
The binary collision bound gives $g\ge A_2(s)$. This function is increasing and concave, with $A_2(0)=0$, by strict convexity of $v\mapsto\ln\Theta(e^v)$. At $s_0=2\ln(289/250)$ one has
```math
               A_2(s_0)>\ln(4/3)>99s_0/100 .                              \tag{3}
```
For exact numerical checks put $u=60653/100000$, $v=20301/100000$ and $y=(289/250)^8/2$. The alternating series for $e^{-1/2}$ through degree nine exceeds $u$, and $v\sum_{j=0}^{12} y^j/j!>1$. Bound $\Theta(1/2)$ from below by $1+2\sum_{j=1}^4u^{j^2}$ and $\Theta(y)$ from above by $1+2v/(1-v^3)$, using $j^2\ge1+3(j-1)$. Nine times the first rational bound exceeds sixteen times the second. The other comparison in (3) is $(4/3)^{100}>(289/250)^{198}$. [Finite theta bound](measure-and-degree-cutoffs-for-the-six-class-sumset-test.md#upper-bound-at-one-finite-width) · [Logarithmic convexity proof](when-one-mixed-return-at-a-small-denominator-persists-through-every-refinement.md#the-threshold-in-the-theta-estimate)

If item 3 fails, take the fixed witness $\alpha$ and use $k=2$. From $g<\ln(4/3)$ and (3) one gets $0<s<s_0$. Concavity gives $g>99s/100$. At $q=2,\theta=49/50$ the coefficient in (2) is strictly positive. Hence every slope tested in $Q(C)$ has exponentially many representations by signed even subtotals at all sufficiently large reducing primes. The strict denominator failure persists by convergence to $g$. A positive proportion of primes in each sufficiently large dyadic interval have a scalar reduction of $\alpha$ of odd squarefree order above $\sqrt p$. This proves that item 2 implies item 3, while item 1 implies item 2 directly. This reasoning permits even a direction with at most $K_a$ common scalars to count as a success, for any $K_a\ge1$ with $\ln K_a=o(a)$, counting zero. At $K_a=1$ this is exactly absence of the slope. It also works for $2\le q<100$ and $\theta=1-q/100$, using tuples with the other entries zero when testing $[1:x:0:\cdots:0]$. [High-order reductions of a fixed unit](which-exact-order-contains-the-most-inverse-power-centers-from-one-line.md)

Every nontorsion unit has a representative of the same measure whose positive powers all generate the same field, by taking a norm over conjugates with torsion ratios. As $G(\alpha^2)\le\ln M(\alpha^2)$ by the embedding count, item 3 gives $M(u)\ge\sqrt{4/3}$ for every nontorsion unit. In the other direction every failure at a single input gives $M(\alpha)<289/250$ by (3). Smyth's theorem forces reciprocity. Writing the minimal polynomial as $f(T)=f_0(T^l)$ with $l$ maximal preserves its measure, and the primitive degree minima through 54 force $\deg f_0\ge56$. In particular $d=\deg(\alpha^2)\ge56$. [Normalization of the unit](a-single-sumset-test-on-the-residue-classes-of-the-original-powers.md#why-a-fixed-number-of-residue-classes-suffices) · [Smyth](https://doi.org/10.1112/blms/3.2.169) · [Mossinghoff, Rhin and Wu](https://doi.org/10.1080/10586458.2008.10128872)

For $m=rd+j$, $0\le j<d$, the independent-block support bound in a single class gives $|B|\ge(r+1)^{d-j}(r+2)^j$. The logarithm is $d$ times the linear interpolation of $\ln(1+t)$ at the integers evaluated at $m/d$. This concave interpolation divided by its argument decreases. At $d=56$ and $m=413$ one has $3^{413}8^{35}9^{21}>4^{413}$. Hence the denominator meets its threshold for all $m\le413$ at a hypothetical failure. This contradiction proves the claimed range through $a=827$. [Independent-block counting lemma](a-measure-bound-at-a-failure-of-the-two-class-test-at-six.md#a-degree-bound-from-independent-blocks)

More generally, if the denominator threshold in (1) is allowed to be $e^{\eta m}$ for an unspecified $\eta>0$, keeping stride two and the same $`98\%`$ word range, the existence of a working $\eta$ is equivalent to the uniform positive fraction problem. One may restrict $\eta\le\ln(4/3)$ in seeking such a threshold. Indeed the equivalence with item 3 works for every such smaller threshold by (3) and (2). A uniform positive measure gap gives a positive lower bound on $G(\alpha^2)$ by $A_2$, and a working threshold gives a measure gap by normalization. At the specific rational base $4/3$, (1) asks for the quantitative bound stated at the outset.

## Direct bounds for the original positions

On the same prime schedule write $A=\Sigma_a(x)$. For every eligible input of positive width,
```math
\begin{aligned}
  |A| &\ge (4/3)^{a/2} && (a\le1215),
  \\ \max\{|J|:\text{the subsets of }J\text{ have distinct sums}\}
      &\ge a/31 && (a\le1736).
\end{aligned}
```
These conclusions concern the original list, including its last position at odd widths. The second one also supplies a passing selection for the weighted problem. Every nonempty subset on such a selection is the only one giving its residue and has weight at most one half.

If all sums are distinct, both bounds follow. Otherwise use a nontorsion lift $\alpha$ preserving their equality partition. Put $d=[\mathbb Q(\alpha):\mathbb Q]$. If $d<56$, the primitive-degree table and the nonreciprocal bound give $M(\alpha)>1.1553551$. This applies also to a polynomial $f_0(T^l)$ since substitution preserves measure. The previously established finite theta bound with parameter four now gives $a^{-1}\ln|A|>(5/24)\ln2>\tfrac12\ln(4/3)$ at every width. The last strict inequality is $2^5 3^{12}>4^{12}$. [Finite theta estimate and its rational margin](measure-and-degree-cutoffs-for-the-six-class-sumset-test.md#upper-bound-at-one-finite-width) · [Primitive-degree table](https://www.tandfonline.com/doi/abs/10.1080/10586458.2008.10128872) · [Nonreciprocal bound](https://doi.org/10.1112/blms/3.2.169)

If $d\ge56$, use the single-class independent-block bound with $a$ in place of $m$. Its logarithm per position is nonincreasing in $a/d$. At $d=56$, $a=1215=21\cdot56+39$, the inequality $22^{34}23^{78}3^{1215}>4^{1215}$ gives the first conclusion. For the second, the first $d$ powers are rationally independent and their subset sums stay distinct after transfer. A collision on the prefix gives $d<a$. Thus for $a\le1736=31\cdot56$ these positions already suffice.

To finish the second conclusion for $d<56$, choose the lexicographically least binary word for each sum. If their restrictions realize every word on a set $J$, the sums on $J$ are distinct. Indeed a collision would allow every representative using the lexicographically larger of its two patterns to be reduced on $J$ while preserving the full sum. By the Sauer–Shelah lemma, if $|J|\le a/31$ for all dissociated sets, then $|A|\le\sum_{i\le a/31}\binom ai\le \exp(a h(1/31))$, where $h(u)=-u\ln u-(1-u)\ln(1-u)$. But $h(1/31)<\tfrac12\ln(4/3)$ by $31^{62}3^{31}<30^{60}4^{31}$. This contradicts the bound at small degree. [Shattering the binary word representatives](how-many-dissociated-subsets-a-passing-weighted-mask-contains.md)

## Exact threshold for a generator with one expanding conjugate

Let $\gamma$ be an algebraic unit with exactly one conjugate outside the closed unit disk, of modulus $R>1$. Suppose $\alpha^l=\gamma$ and $[\mathbb Q(\alpha):\mathbb Q(\gamma)]=l$. In test (1) on the powers of $\alpha$, an even $l$ gives success at every width. For odd $l$, every width passes if $R\ge\sqrt{4/3}$, and every sufficiently large width fails if $1<R<\sqrt{4/3}$.

For even $l$, the tower degrees give $[\mathbb Q(\alpha):\mathbb Q(\alpha^2)]=2$. The test slope $\alpha$ therefore has no representation on the even powers. For odd $l$, $\mathbb Q(\gamma)=\mathbb Q(\gamma^2)$ since the unique expanding conjugate cannot have both signs among the conjugates. Hence $\gamma\in\mathbb Q(\alpha^2)$ and $\alpha=\gamma/(\alpha^2)^{(l-1)/2}$ belongs there as well. Sort the even powers by exponent modulo $l$. The coefficient subset sums in the $l$ basis directions vary independently, each along consecutive powers of $\gamma^2$ up to a scalar. On its real expanding embedding the binary sum count at length $j$ is at least $\min(2,R^2)^j$. For $R^2\ge2$ this follows by leading-term dominance. For $1<R^2<2$, the two maps $u\mapsto u/R^2$ and $u\mapsto (u+1)/R^2$ cover the interval $[0,1/(R^2-1)]$ by their images there. Its depth-$`j`$ cover gives the bound by total length. Multiplying over all directions yields $|B|\ge\min(2,R^2)^m$. The full degree gives $M(\alpha)=R$. When $R^2<4/3$ the embedding count thus also gives $g=s=2\ln R$, so $|B|<(4/3)^m$ eventually. Equation (2) shows that every tested slope then has at least $\exp(m\ln(R)/25-O_\alpha(\ln m))$ common scalars. The same conclusions hold on the prescribed widths at all sufficiently large scalar reductions of this fixed source, since signed-word equalities and their cross products have norms below $p$. [Factorization of the binary counts across a full-degree radical](the-primitive-degree-at-a-failure-of-the-augmented-fifth-stride-test.md#passing-conditions-uniform-over-the-degree-and-the-radical)
