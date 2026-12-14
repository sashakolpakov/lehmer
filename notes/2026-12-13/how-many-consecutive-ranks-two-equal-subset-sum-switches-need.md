# How many consecutive ranks two equal subset-sum switches need

Let $U$ and $m$ be positive integers with $m\ge U$. List an arbitrary $m$-element subset of $[1,Um]$ in increasing order as $v_0,\ldots,v_{m-1}$. For a subset $I$ of the ranks write $W_I(T)=\sum_{i\in I}T^i$. A switch replaces $I$ by a different subset $J$ with the same ordinary integer sum of labels. Its width is the length of the shortest interval containing all changed ranks. Two switches from the same $I$ pass if their difference polynomials $W_J-W_I$ and $W_K-W_I$ have no common nonzero root outside the roots of unity.

**Open problem.** Does some absolute $C$ guarantee two passing switches of width at most $\lceil C\ln U\rceil$, on disjoint intervals, in a group of maximum multiplicity of an integer sum, for every sufficiently large $U$ and all $m\ge U$? The width depends only on the reciprocal density $U$. One may even set $U=\lfloor\ln m\rfloor$ throughout, so the inputs are fairly dense sets of ordinary integers and the requested switches have width $O(\ln\ln m)$.

This is equivalent to the uniform weighted prime-cycle selection problem. It remains equivalent if the group and the common initial subset may be chosen freely, or if the two switches can start from unrelated subsets and may overlap. A counterexample for a proposed constant can obstruct *every* change in every interval of that width at the same nonzero noncyclotomic root. [Global three-subset reduction](common-roots-of-equal-subset-sums-of-increasing-integers.md)

Unconditionally, for every fixed $C>4/9$, the two switches exist with width
```math
          b=\left\lceil C\ln U
                  \left(\frac{\ln\ln U}{\ln\ln\ln U}\right)^3\right\rceil .
```
In every group of maximum multiplicity, a proportion tending to one of its members can serve as the initial subset. For each such initial subset one can simultaneously choose switches on many disjoint intervals such that every two pass. For the test using a single switch whose only nonzero roots are roots of unity, the worst width is of order $U$. At every sufficiently large $U$ and $m\ge U^2$, the worst width lies between $(1/2-\epsilon)U$ and $(4+\epsilon)U$ for every fixed $\epsilon>0$.

## The local counts around one member of a maximum group

Partition the first $nb$ ranks into $n=\lfloor m/b\rfloor$ adjacent windows of length $b$. Use either the displayed width or $b=\lceil C\ln U\rceil$. Put $Z=\ln U$. In a window let $L$ be the last label minus the first. The sum of these ranges over the disjoint windows is at most $Um$. For all large $U$, $m/n\le2b$, so at most $n/Z$ windows have $L>2bUZ$.

In each remaining window there are at most $K=(b+1)(1+2b^2 UZ)$ distinct sums. Indeed, record the subset cardinality and subtract the first label from every site. The remaining sum is an integer between zero and $bL$. For a uniformly random binary word, its local sum therefore has fewer than $2^b/D$ local representations with probability at most $K/D$, where $D=KZ^2$. At these widths $\ln D=\ln U+O_C(\ln\ln U)$.

The bad-window events in these disjoint windows are independent. If $s=\lceil n/\sqrt Z\rceil$, the probability that at least $s$ of them are bad is at most $\binom ns Z^{-2s}\le (\mathrm e Z^{-3/2})^s$. Every largest group has density at least $1/(1+Um^2)$ among all binary words. Conditioning on membership in any such group multiplies this failure bound by at most $1+Um^2$. The result tends to zero uniformly for $m\ge U$, since $n/\sqrt Z\gg_C m/(\ln U)^3$ for these widths and $m/\ln(2m)$ is eventually increasing. Hence a proportion $1-o(1)$ of every largest group has at least $n(1-O(1/\sqrt Z))$ windows with local multiplicity at least $2^b/D$. The outside bits are held fixed in each switch.

## Keeping the two differences apart at all noncyclotomic roots

Let $E_b$ be a common lower bound for minus the natural logarithm of the maximum atom of the fair binary sum on $1,\alpha,\ldots,\alpha^{b-1}$ for every nontorsion unit $\alpha$ which is a root of a nonzero ternary polynomial of degree below $b$. At an initial subset as above, take any nontrivial switch in one good window. Its difference, after removing the initial monomial, has at most $b-1$ nonzero roots. Every root is a unit because the two end coefficients are units. For any noncyclotomic root $\alpha$ of that difference, at most $2^b e^{-E_b}$ words in another window have the same value at $\alpha$ as its initial word. Translating a window multiplies all power sums by a nonzero scalar. Among the local alternatives in any other good window the fraction excluded by these roots or by repetition is therefore at most $D(2^{-b}+b e^{-E_b})$.

More generally, having chosen $j$ switches in distinct good windows, the same argument can add a new switch in any further good window if
```math
                       D(2^{-b}+jb e^{-E_b})<1 .
```
The result guarantees pairwise passing anchored differences and each switch lies in the same maximum group. Disjointness also allows all chosen switches to be performed independently at the common anchor while preserving its integer sum.

Uniformly as $b\to\infty$ one can use
```math
   E_b\ge(9/4-o(1))b(\ln\ln b/\ln b)^3 .
```
For instance, for a primitive irreducible factor with logarithmic measure $H$, the Gaussian peak bound gives $E_b\ge I(H)$ times $b$, where
```math
 I(H)=\tfrac12\big((1+t)\ln(1+t)+(1-t)\ln(1-t)\big),
 \qquad t=\sqrt{1-e^{-2H}} .
```
The function is increasing and $I(H)=H+O(H^2)$ near zero. Louboutin's lower bound on $H$ at degree below $b$, together with the fixed lower bound at bounded degree, gives the result. [Peak bound including gapped words](what-one-large-binary-fiber-forces-on-the-common-factors-of-its-returns.md#a-peak-bound-that-survives-arbitrary-gaps) · [Height estimate and uniform binary peak bound](common-roots-of-equal-subset-sums-of-increasing-integers.md#three-subsets-in-a-single-sum-fiber-suffice)

At the displayed unconditional width $E_b\ge((9/4)C-o(1))\ln U$. Consequently for any fixed $0<\xi<(9/4)C-1$ the greedy construction selects at least $\min(\lfloor n/2\rfloor,\lfloor U^\xi\rfloor)$ pairwise passing switches. If the infimum $`H_*`$ of the positive logarithmic measures of units is positive, the same proof works with $b=\lceil C\ln U\rceil$ for every $`C>1/I(H_*)`$. It permits any $`0<\xi<C I(H_*)-1`$ at those widths. In particular the conditional conclusion supplies the required two switches.

At $C=7$ a failure on a sufficiently large input forces an irreducible factor of an actual local difference with $M<293/250=1.172$. Indeed take a good anchor and any nontrivial switch in a good window. If its trimmed polynomial has only monomial and cyclotomic factors, any nontrivial switch in another good window passes. Otherwise let $H$ be the least positive logarithmic measure of its factors. If the assertion fails, all choices in another good window are excluded, giving the finite inequality

```math
            I(H)\le b^{-1}\ln\frac{bD}{1-D2^{-b}}
```
provided $D2^{-b}<1$ and there are at least two good windows. Its right side tends to $1/7$. At $z=1-(250/293)^2$ the rational sum $\sum_{j=1}^4 z^j/(2j(2j-1))$ exceeds $1/7$ and is below $I(\ln(293/250))$ by the entropy power series. This yields the strict measure cutoff, below the degree-ten example. Smyth's theorem and the degree-by-degree computation through $54$ imply that such a factor is reciprocal of even degree at least $56$. [Measure and degree cutoffs](a-measure-bound-at-a-failure-of-the-two-class-test-at-six.md)

## An increasing sequence obstructing every short switch

Fix a nontorsion unit $\alpha$ of degree $d$ and logarithmic measure $H$. Its minimal polynomial has a nonzero scalar reduction $x$ at infinitely many primes $p$. Indeed its constant coefficient is a unit. Evaluating at a large multiple of any alleged complete finite list of prime divisors of its integer values gives a value of magnitude greater than one, divisible by none of the listed primes. Set $U=p$ and, for every $m\ge p$, use
```math
               v_i=p i+[x^i]_p,qquad 0\le i\lt m ,
```
where brackets denote the least positive representative. The labels increase strictly and are all at most $pm$.

Every switch of width at most $b=\lceil C\ln p\rceil$ gives, after trimming a monomial, a nonzero signed polynomial $F$ of degree below $b$ with $F(x)=0\bmod p$. The norm of $F(\alpha)$ is divisible by $p$ and has absolute value at most $b^d\exp((b-1)H)$. When $CH<1$ this upper bound is below $p$ for all sufficiently large reducing primes of this fixed unit. Thus every such switch, anywhere and starting in any sum group, vanishes at the same $\alpha$. This rules out every $`C<1/H_*`$, with all finite $C$ ruled out if $`H_*=0`$. Taking $m=\lceil\exp(p)\rceil$ makes $U=\lfloor\ln m\rfloor$ exactly. The degree-ten unit already excludes $C<6.15924\ldots$. [Degree-ten source and constant](a-logarithmic-progression-extension-at-one-width-per-dimension.md#the-first-open-integer-choice-and-a-finite-product-calculation)

## When a single difference must have only cyclotomic factors

For the lower bound use the same labels with a primitive root $x$ at any prime $U=p$. They work for every $m\ge p$. Any local difference again vanishes at $x$ in characteristic $p$. If a cyclotomic factor $\Phi_k$ vanishes there, then $k/p^{v_p(k)}=p-1$. This follows by removing the $p$-power part in the characteristic-$`p`$ cyclotomic factorization, then using the exact order of a root of $\Phi_s$ for $p\nmid s$. Hence $\varphi(k)\ge\varphi(p-1)$. A difference of width at most $\varphi(p-1)$ has smaller degree after its initial monomial is removed, so it must have a noncyclotomic factor. The elementary estimate $\varphi(t)=t^{1-o(1)}$ follows for example from $t/\varphi(t)\le2^{\omega(t)}$ and $\omega(t)!\le t$, where $\omega$ counts distinct prime factors.

For any fixed $\epsilon>0$ and every sufficiently large $U$ there is a prime $p\le U$ with $\varphi(p-1)>(1/2-\epsilon)U$. To verify this, fix a small $\delta>0$ and a large integer $Y$, and put $M=\prod_{q\le Y}q$ over primes. Take primes $p\equiv-1\bmod M$ in $((1-\delta)U,U]$. Their number is asymptotic to $\delta U/(\varphi(M)\ln U)$ by the prime number theorem in a fixed progression. No odd prime at most $Y$ divides $p-1$. For $Y<q\le U^{1/3}$, the additional condition $p\equiv1\bmod q$ selects one invertible class modulo $qM$. The Brun–Titchmarsh inequality in this interval bounds the relative proportion by $4/(q-1)$ for all sufficiently large $U$, uniformly in $q$. At most three prime factors above $U^{1/3}$ divide any $p-1$. Thus the mean of $\sum_{q\mid p-1,\ q>Y}1/q$ is at most $4\sum_{n>Y}1/(n(n-1))+o(1)$. For some $p$ the sum is this small, whence $\varphi(p-1)/(p-1)\ge(1-4/Y-o(1))/2$ by the product formula. Choose $\delta$ small and $Y$ large in terms of $\epsilon$. The primitive-root list at this $p$ lies in $[1,Um]$ for every $m\ge U$, proving the uniform lower bound. [Brun–Titchmarsh on an interval](https://dms.umontreal.ca/~andrew/PDF/Book.To1.4.pdf#page=44)

For the upper bound fix $C>4$, take $b=\lceil C U\rceil$, $m\ge U^2$ and choose $1<\lambda<C/4$. At least $(1-1/\lambda-o(1))n$ windows have range at most $\lambda Ub$, since the sum of ranges is at most $Um$ and $m/(nb)=1+o(1)$ uniformly. Such a window contains two equal positive gaps $v_{i+1}-v_i=v_{j+1}-v_j$ with $j\ge i+2$. Otherwise each gap size occurs at most twice. The sum of $b-1$ such positive integers is at least $(b-1)^2/4>\lambda Ub$ for all large $U$. On the four indicated ranks the difference
```math
                  T^i+T^{j+1}-T^{i+1}-T^j=T^i(1-T)(1-T^{j-i})
```
is a return with only monomial and cyclotomic factors. Choose one such pattern in each of the small-range windows. A uniform initial subset permits its switch in either orientation with probability $1/8$, independently in the different windows. The chance of missing all switches is at most $(7/8)^{(1-1/\lambda-o(1))n}$. After multiplication by $1+Um^2$ this still tends to zero uniformly for $m\ge U^2$. Thus almost every member of every largest group admits a single switch of the stated width. This proves the claimed upper bound on the worst one-switch width.
