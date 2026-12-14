# Reading the large prime divisors of the exponent gcd from one subset collision

Let $p$ be prime, $n=\lceil\log_2p\rceil$, $a=\lfloor\log_2 n\rfloor$, and let $x$ have multiplicative order at least $n$ modulo $p$. Work with the $a$ sites $1,x,\ldots,x^{a-1}$. A **signed return** is a nonzero vector $`w\in\{-1,0,1\}^a`$ with $\sum_j w_jx^j=0\bmod p$. Write $s(w)$ for the gcd of the differences between its occupied indices. A return is primitive if no proper nonempty subset of its terms sums to zero with the same signs. For an integer $b\ge1$, write $b_{>L}$ for the product of its full prime powers whose primes exceed $L=(\ln(2a))^4$. An empty product is one.

Here are three consequences for the original subset sums at all sufficiently large widths.

* Given **any** collection of witnessed returns $w$, the first $b$ original powers have $2^b$ distinct subset sums, where $b$ is the least common multiple of the integers $s(w)_{>L}$ in the collection. In particular two witnesses on distinct prime strides with product at least $\eta a$ certify at least $2^{\eta a}$ different sums. Both primes must exceed $L$. A witness on stride $h$ is just a collision between two different subsets of one residue class of indices modulo $h$.
* Every primitive signed return gives **the same** value of $s(w)_{>L}$. This is the full large-prime part of the exponent gcd of the irreducible polynomial lifting the collisions. It is detected by one return, even when different primitive returns have different supports and signs.
* Suppose a prime stride $h$ satisfies $0.409\le h\ln a/a\le0.411$, and there is a witness on this stride. If the frequency count below reaches $p\exp(-0.893a)$, **all $a$ sites** meet the weighted bound. For each residue, sum $2^{-|S|}$ over the subsets reaching it, including the empty subset at zero. Each such sum is at most one.

The frequency count in the third assertion includes every $\xi\bmod p$ satisfying
```math
\left|\sum_{j=0}^{a-1}\exp(2\pi i\xi x^j/p)\right|\ge a-1.
```
The exact number of distinct ordinary sums in this case is
```math
(F_{m+3}-1)^{h-r}(F_{m+4}-1)^r,\qquad a=hm+r,\quad 0\le r\lt h,
```
where $F_0=0,\ F_1=1$ and $F_{j+2}=F_{j+1}+F_j$. In particular its logarithm is $a\ln((1+\sqrt5)/2)+O(h)$.

## What a single collision implies

Whenever a return exists, there is a unique monic irreducible integral factor $P$ of any normalized returning word with $P(x)=0\bmod p$. Normalize by removing the initial power and making the polynomial monic. It then has constant term $\pm1$. All normalized returns have Mahler measure at most $\sqrt a$ by the coefficient two-norm bound. Distinct irreducible factors vanishing at $x$ would have a nonzero resultant divisible by $p$ but of absolute value at most $2^{a^2}(\sqrt a)^{2a}<p$. This bound follows by multiplying the root differences. Thus the marked factor is unique across all words. Divisibility by $P$ is also sufficient for a word to vanish at $x$. The factor is nontorsion, since a cyclotomic polynomial of degree at most $a$ has order at most $2a^2$, whereas the order of $x$ is at least $2^a$. Here $\varphi(k)\ge\sqrt{k/2}$ follows prime power by prime power. Write $g(P)$ for the gcd of its positive exponents and $D=\deg P$. [Binary lifting on the original prime prefix](../2026-12-13/a-sparse-signed-span-for-every-power-when-the-weighted-rank-is-small.md)

We first show that $h\mid g(P)$ whenever a return lies on one residue class modulo $h$ and every prime dividing $h$ exceeds $L$. Remove the initial power and write that word as $V(T^h)$ with $V$ monic signed and $V(0)=\pm1$. Choose an irreducible factor $Q$ of $V$ vanishing at $x^h$ modulo $p$. Its root $\alpha$ is a unit and $H=\ln M(Q)\le(\ln a)/2$. It is nontorsion because the order of $x^h$ is at least $2^a/h>2a^2$. Also $h\deg Q<a$.

For sufficiently large $a$, every nontorsion unit $v$ of degree at most $a$ satisfies
```math
 \ln M(v)\ge c_0\left(\frac{\ln\ln a}{\ln a}\right)^3
```
with an absolute $c_0>0$. This follows from Voutier's degree-dependent bound, monotonicity for large degree, and the positive minimum in bounded degree. For the latter it suffices to consider $M\le 2$, which bounds each coefficient at fixed degree. Consequently for every prime $q>L$ we have $q\ln M(v)>(\ln a)/2$ for large $a$. [Voutier, An effective lower bound for the height of algebraic numbers](https://arxiv.org/abs/1211.3110)

Adjoin successive roots of orders the prime factors $q$ of $h$, including their repetitions. At a given stage let $\beta$ be the current unit and $K=\mathbb Q(\beta)$. Inductively its logarithmic measure is $H$. If a root of $T^q-\beta$ had degree $e<q$ over $K$, its relative norm $u$ would satisfy $u^q=\beta^e$. Since $\gcd(e,q)=1$, Bézout gives $\beta=v^q$ for some $v\in K$. Then $\mathbb Q(v)=K$, $v$ is a nontorsion unit, and $\ln M(\beta)=q\ln M(v)$. This contradicts the bound just proved since every degree encountered is at most $h\deg Q<a$. Thus the next extension has degree $q$. The new minimal polynomial results by substituting $T^q$ in the previous one, which preserves Mahler measure. Induction proves that $Q(T^h)$ is irreducible. It vanishes at $x$, so it equals $P$.

Apply this to $h=s(w)_{>L}$ for each witness. Their least common multiple divides $g(P)$, and $g(P)\le D$. The first $D$ sites distinguish all binary words because their differences have degree less than $D$. This proves the first assertion. For the reverse divisibility at a primitive return, write $P(T)=A(T^{g(P)})$ and let $z$ be a root. The elements $1,z,\ldots,z^{g(P)-1}$ are independent over $\mathbb Q(z^{g(P)})$ by the degree formula. Every returning word breaks into separately returning words on its occupied residue classes. A primitive one occupies a single class, so $g(P)\mid s(w)$. This proves the second assertion, including multiplicities of prime factors.

## How much of an arbitrary stride can be lost

There is also a bound covering **every** prime power in a witnessed stride $h$, including powers of two. Let $s$ be the number of terms in the signed witness, let $z$ be a root of $P$, and set $\beta=z^h$, $K=\mathbb Q(\beta)$, $d=[K:\mathbb Q]$, $G=\gcd(h,g(P))$. The witness gives a signed equation for $\beta$ with $s$ terms, so $H_\beta=\ln M(\beta)\le(\ln s)/2$ and $d\le(a-1)/h$. Then

```math
\frac{h}{G}\le
  1.4\cdot10^{42}\, H_\beta
       \left(\frac{\ln(2d)}{\ln\ln(5d)}\right)^4 .
```

In particular if $g(P)=1$, every stride exceeding $C\ln(2a)(\ln(2a)/\ln\ln(5a))^4$ has all binary sums distinct on each of its rows, with an absolute $C$. For a primitive signed return at any input, take $h=s(w)$. Then $G=g(P)$, so the bound estimates exactly how much its observed gap gcd can exceed the actual polynomial gcd. A sparse witness improves the numerator through $\ln s$.

To prove this, write $m=h/G$ and $t=z^G$. The minimal polynomial of $t$ has exponent gcd $g(P)/G$, coprime to $m$, and $\beta=t^m$. Put $E=K(\mu_m)$, adjoining all $m$-th roots of unity. The splitting field $E(t)$ of $T^m-\beta$ over $E$ has automorphisms acting by $t\mapsto\zeta t$ for a subgroup of $\mu_m$, of order $b\mid m$. Every conjugate of $t$ therefore occurs with its entire $\mu_b$ orbit: apply an embedding to the orbit of $t$, noting that it permutes $\mu_b$. The minimal polynomial of $t$ is consequently a polynomial in $T^b$. This forces $b=1$. Thus $t\in K(\mu_m)$, and its degree over $\mathbb Q^{\rm ab}$, the maximal abelian extension of the rationals, is at most $d$. Its absolute logarithmic Weil height is $H_\beta/(dm)$. Apply Rovera's corrected explicit relative height bound, Theorem 1.2, using the monotonicity of $\ln(2d)/\ln\ln(5d)$. This proves the inequality. The published relative height theorem of Amoroso and Zannier also gives a polylogarithmic bound with exponent thirteen in place of four and an unspecified absolute constant. [Rovera, Theorem 1.2 and Appendix B, December 2026 preprint](https://arxiv.org/html/2612.08848v1#S1) · [Amoroso and Zannier, Theorem 1.1](https://www.numdam.org/item/ASNSP_2000_4_29_3_711_0/)

An arithmetic version can be stronger at a particular input. Let $\nu$ be the largest positive integer dividing the class of $\beta$ in the free abelian group of units of $K$ modulo roots of unity. Then $m\le\nu^2$. In particular $\nu=1$ forces $h\mid g(P)$ for every witnessed stride, including even strides.

Indeed $`\mathop{\mathrm{Gal}}(E/K)`$ is abelian. Identify $\mu_m$ with $\mathbb Z/m\mathbb Z$ by a primitive root $\zeta$, write $\sigma(t)/t=\zeta^{c_\sigma}$ and let $\chi_\sigma$ be its action on $\zeta$. Commutativity gives $(\chi_\sigma-1)c_\tau=(\chi_\tau-1)c_\sigma$ modulo $m$. Write $`w=\gcd(m,\{\chi_\sigma-1\}_\sigma)=|\mu_m\cap K|`$. Taking a Bézout combination gives one integer $c$ satisfying $w c_\tau=(\chi_\tau-1)c$ modulo $m$ for all $\tau$. Hence $v=t^w/\zeta^c$ belongs to $K$, and $v^m=\beta^w$. In the free unit group this implies $m\mid w\nu$. Independently the relative norm of $t$ from $K(t)$ to $K$ has $m$-th power $\beta^e$, where $e=[K(t):K]$, so $m\mid e\nu$. Since $K$ contains $\mu_w$ and $t\in E$, one has $e\le\varphi(m)/\varphi(w)\le m/w$. Thus $w\le\nu$ and $m\le w\nu\le\nu^2$. The case $m=1$ is immediate.

## A positive fraction from one separated collision at any stride

There is a useful criterion requiring **no divisibility among the indices at all**. Suppose the successive gaps of one witnessed signed return are all at least $\eta a/\ln a$, with fixed $\eta>0$. If the fraction $f$ of frequencies at the $a-1$ threshold is at least $e^{-Ka}$ for some fixed $K>0$, the original list contains a fixed positive fraction of sites with distinct subset sums. Both conditions refer to the same finite list. The return can be tested just by sorting its indices.

Indeed let $R$ be the largest modulus of a root of $P$. Evaluate that signed word at a root of modulus $R>1$. If $R^{\eta a/\ln a}\ge2$, the sum of the magnitudes of all the earlier terms is strictly less than the magnitude of the last term by the finite geometric series. Hence $\ln R<(\ln2)(\ln a)/(\eta a)$. The dimension bound $f\le(C/\sqrt a)^D$ implies $D\le (2K+o(1))a/\ln a$, uniformly. The capacity inequality $(6+10D\ln R)\ln M(P)\ge1$ now gives

```math
 \liminf \ln M(P)\ \ge\ \big(6+20K\ln(2)/\eta\big)^{-1}.
```

For any fixed $H_1$ strictly below this right side and above zero, at every sufficiently large qualifying input at least $0.67a/\lceil(\ln23)/(2H_1)\rceil$ original positions have distinct binary sums.

For $\eta=0.409$ and $K=0.893$ one can retain **more than $a/83$ sites**, even when all gaps are different. Use the joint dimension and measure estimate at this radius. It gives $H+D\ln a/(2a)\le K+o(1)$, in the sense of an upper limit, where $H=\ln M(P)$. Indeed its measure term has coefficient $1-\epsilon$ for every fixed $\epsilon>0$ and its error is $O_\epsilon(D/a)=o(1)$. Truncating the measure initially at $K+1$ and then letting $\epsilon$ tend to zero yields the claimed bound. The stronger capacity inequality $(1-3H)_+^2\le10 D H\ln R$ now implies that any subsequential limit $v$ of $H$ satisfies
```math
             (1-3v)_+^2\le [20\ln(2)/\eta] v(K-v).
```
The smaller root of $(1-3v)^2=[20\ln(2)/\eta]v(K-v)$ exceeds $0.02852$. This follows already by substituting $0.02852$ into the two sides and observing that the left side decreases and the right side increases up to that point. Thus eventually $H\ge0.02852$. The all-width extraction gives $0.67a/55>a/83$ sites. [Dimension bound at this radius](how-degree-changes-the-outer-annulus-on-one-list-and-its-strides.md) · [Capacity and house inequality](../../research/lehmer-mahler-measure/a-quadratic-lehmer-bound-from-the-capacity-of-a-disk-and-radial-slits.md) · [Extraction on the original list](../2026-12-13/how-many-original-power-positions-survive-deleting-disjoint-signed-returns.md)

The support alone also gives a finite inequality with no spectral hypothesis. Let its indices be $i_0<\cdots<i_k$. Choose any $t>0$ such that
```math
    \min\left(\sum_{j\lt k}e^{-t(i_k-i_j)},
              \ \sum_{j>0}e^{-t(i_j-i_0)}\right)\le1 .
```
For the first sum the leading-term argument gives $\ln R\le t$. For the second sum reverse the word and use the inverse unit, whose degree and measure are the same. Write $r$ for the largest number of original sites with distinct binary sums. Then
```math
              r\left(1+3\ln23+5r t\ln23\right)\ge0.67a .
```
In fact $D\le r$, and the all-width extraction bound gives $r(1+\ln(23)/(2H))\ge0.67a$ for $H=\ln M(P)$. The capacity inequality bounds $1/H$ above by $6+10Dt$, giving the assertion. If the minimum gap is $s$, one may take $t=(\ln2)/s$. In fact $r>\sqrt{as}/17$ for all $1\le s<a$, since $(1+3\ln23)/17+(5\ln2\ln23)/17^2<0.65$. This allows arbitrarily uneven spacings. The additional frequency hypothesis $f\ge e^{-Ka}$ gives the fixed positive fraction above at gaps of order $a/\ln a$.

## Recognizing the golden ratio from a prime-stride collision

For the third assertion $h>L$ and $P=Q(T^h)$ by the same argument. Each root of $Q$ has magnitude less than two since $Q$ divides a monic signed word $V$. Put $d=\deg Q$ and $D=dh$. First we bound $d$ uniformly from the frequency count. At any counted frequency the phases have total squared distance at most two from their complex average. The sum of the squares of adjacent chord lengths is at most eight. Consequently the first $D$ phases of the difference frequency $(x-1)\xi$, in centered turns, have squared sum at most $1/2$. Indeed $|e^{2\pi i t}-1|\ge4|t|$ for $|t|\le1/2$, and $D\le a-1$.

The $p$ starting points belong to the lattice $\mathbb Z^D+p^{-1}\mathbb Z(1,x,\ldots,x^{D-1})$ of covolume $1/p$. Its covering radius is at most $\exp(O(a^2))p^{-1/D}$. To see this, some nonzero rational lattice vector has length at most $`2\sqrt D\,p^{-1/D}`$ by pigeonholing the $p$ points in the unit cube. Its first $D$ iterates starting at the vector itself under the integral companion shift of $P$ are independent by irreducibility. They stay in the lattice and their lengths increase by at most $\exp(O(a^2))$ since the coefficients of $P$ are bounded by $2^a\sqrt a$. The parallelepiped of these vectors gives the covering bound. It is $o(1/D)$ since $\ln p\gg2^a$. As multiplication by $x-1$ permutes the frequencies, Voronoi cells at their centered lifts bound the qualifying fraction $f$ by the volume of a ball of radius $1/\sqrt2+o(1/D)$. Hence $-\ln f\ge(D/2)\ln D-O(D)$. If $d\ge5$, monotonicity of this lower bound for large $D$ and $D\ge5h$ give a rate $-\ln f/a\ge5(0.409)/2-o(1)>0.893$. Thus $d\le4$. The root bound of two leaves finitely many possible $Q$.

Let $b=h\ln a/a$. Uniformly over this finite set, the count at the radius in question gives
```math
              -a^{-1}\ln f=\ln M(Q)+bd/2+o(1).
```
Indeed $\ln h=\ln a-O(\ln\ln a)$ and $a/h\to\infty$, so this is the growing-stride annulus formula at the actual threshold $a-1$. [Proof by counting the joint row recurrences](the-critical-annulus-when-the-exponent-gcd-and-the-row-length-both-grow.md)

Here are elementary checks in the remaining degrees. A nontorsion quadratic unit has minimum measure $\varphi=(1+\sqrt5)/2$, attained just by $T^2\pm T-1$. At norm $-1$ the absolute trace is at least one, and the next trace magnitude two gives measure $1+\sqrt2$. At norm $+1$ the least absolute trace for a nontorsion unit is three.

A cubic unit has measure at least the real root $\theta>1$ of $\theta^3=\theta+1$. If its measure were smaller and all roots were real, each would satisfy $|1-z^2|<1$ since $\theta<\sqrt2$. This contradicts the nonzero integer product $|Q(1)Q(-1)|$. Otherwise sign and inversion give a unique real root $1<s<\theta$ and a conjugate pair of modulus $s^{-1/2}$. Write the polynomial $T^3-A T^2+B T-1$. Its integer trace satisfies $A\ge s-2/\sqrt s>-1$. Now $B-A=(s-1)A-s^2+1/s>-1$ by $s^3<s+1$, whereas $B-A=Q(1)<0$, an impossibility.

For a quartic it suffices to exclude $\ln M(Q)\le0.08$. With $H=\ln M(Q)$, the power traces of the unit and its inverse differ by at most $4\sinh(jH)<1$ for $j=1,2$. Indeed pair each $z^j$ with $1/\bar z^j$ and sum separately over growing and contracting roots, using $\sum\ln^+|z|=\sum\ln^+|1/z|=H$ and superadditivity of $\sinh$ on nonnegative arguments. The two traces are thus equal for each $j$. Newton's identities give equality of the first two nonleading coefficients of the polynomial and its normalized reverse. For a quartic this forces reciprocity, since an antireciprocal polynomial vanishes at one. Write $Q(T)=T^2 B(T+T^{-1})$ for a monic integral quadratic $B$. If any real root $z$ has $|z|>1$, its trace $v=z+1/z$ lies within $2\cosh(0.08)-2$ of one of $\pm2$. The second trace has magnitude at most $2\cosh(0.08)$ by the same bound on root moduli. This would give $0<|B(\pm2)|<1$ at the nearer sign. If a nonreal root $z$ is off the circle, its trace is nonreal and has imaginary part at most $2\sinh(0.08)<1/2$. A nonreal root of an integral monic quadratic has imaginary part at least $1/2$ by its discriminant. The remaining possibility has all roots on the unit circle, excluded by Kronecker's theorem.

There are no nontorsion degree-one units. The cubic rate is at least $\ln\theta+3(0.409)/2>0.894$, and the quartic rate exceeds $0.08+2(0.409)=0.898$. The quadratic rate for a golden root is at most $\ln\varphi+0.411<0.893$. Hence precisely the two golden polynomials survive the cut. The hypotheses occur in every sufficiently large prime dyad, for example with $h$ a prime asymptotic to $0.410a/\ln a$ and $Q=T^2-T-1$. For large $h$ the norm argument proves irreducibility at this fixed $Q$. Its substituted signed relation has degree $2h<a$, and the native binary partition occurs at an eligible prime in the dyad. [Realization of prescribed binary partitions](../2026-12-13/realizing-the-worst-weighted-subset-masks-in-every-prime-dyad.md)

Finally each polynomial has a positive real root, either $\varphi$ or $1/\varphi$. Reversing the sites in a row and rescaling handles the latter. For a positive sum $y$ on a golden row the largest occupied site lies in $(y/\varphi^2,y]$ by the finite geometric sum. There are at most two candidates. Removing that site contributes weight $1/2$ times a fiber on a shorter row. Induction bounds the weight at every $y$ by one, including the empty subset at zero. The $h$ independent rows multiply these bounds.

For the ordinary count write a row in decreasing place order. Replacing $011$ by $100$ preserves its sum and increases the word lexicographically, so the procedure ends. Different words avoiding $011$ have different sums: at their first differing position $j$, the word using zero can use at most $\varphi^{j-1}+\varphi^{j-3}+\cdots<\varphi^j$ below it, since no adjacent ones can follow that zero. Thus the number of sums is the number of words avoiding $011$. At row length $m+1$ a leading one allows every such length-$`m`$ word, and a leading zero allows the $F_{m+2}$ length-$`m`$ words without adjacent ones. Starting with one empty word gives $F_{m+3}-1$ at length $m$. Multiplication over the original rows gives the displayed count.

## The least decay rate on primes with a witnessed stride

Fix $c>0$ and prescribe primes $h=h(a)$ with $h\ln a/a\to c$. In each dyad $2^{n-1}<p<2^n$, restrict to eligible multipliers with at least one binary collision on a row of stride $h$. Then the minimum of $-a^{-1}\ln f$ in this dyad tends to
```math
\min_Q\left(\ln M(Q)+\tfrac c2\deg Q\right),
```
over all monic irreducible nontorsion unit polynomials. This is a finite search for each $c$. In fact for any sequence with bounded decay rate the lattice ball bound above gives bounded $d=\deg Q$ since $D=dh$. Roots of the signed row equation have modulus less than two, so the possibilities for $Q$ at these marks form a finite set. Each fixed $Q$ gives its displayed rate by the row formula.

Conversely the golden polynomial bounds the minimum by $\ln\varphi+c$. This bounds the degree of any contender and gives $\ln M(Q)\le\ln\varphi$, since $\deg Q\ge2$. The degree and measure bounds give finitely many coefficient vectors. Every such polynomial has a signed multiple: for a fixed root $\beta$, binary sums of length $j$ have at most $O_Q((j+1)^d M(Q)^j)$ values. Indeed at each conjugate $z$ their magnitude is at most $j\max(1,|z|)^{j-1}$, and partitioning the real and complex coordinate rectangles into boxes of diameter below one separates integral endpoints by the norm. Since $M(Q)<2$, two words eventually coincide. Fix one such signed multiple. Substitution of $T^h$ fits inside the original width for all sufficiently large $a$. The norm argument gives irreducibility of $Q(T^h)$. Apply the degree-one prime count directly in the field of a root of this polynomial to realize a scalar root of the required factor. Its degree is $O_Q(a)$, its log discriminant is $O_Q(a\ln a)$, and excluding prime divisors of the norms of the first $n$ power differences ensures the order condition. This realizes the minimum in each dyad up to $o(1)$ in its rate. [Degree-one prime count and removal of small orders](../2026-12-13/realizing-the-worst-weighted-subset-masks-in-every-prime-dyad.md#an-effective-count-of-degree-one-reductions)

These results leave open whether every eligible multiplier has exponentially many subset sums. In particular a collision on the original list does not force a collision on a prescribed prime stride. At a golden root, for instance, sufficiently spaced powers themselves have all binary sums distinct by largest-term dominance.
