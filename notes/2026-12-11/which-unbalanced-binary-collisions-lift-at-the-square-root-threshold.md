# Which signed collisions of the original powers lift at the square-root threshold

Let $`p`$ be prime, $`n=\lfloor\log_2p\rfloor`$, and $`S_n(x)`$ the set of evaluations at $`x`$ of all binary words on the positions $`0,\ldots,n-1`$. Let $`K_2(x)`$ be the reciprocal of the collision probability of two independent fair words. Define

```math
 D(p)=\frac{\sqrt p}{\sqrt{\ln p}\,\ln\ln p},\qquad
 \gamma=(1/2-0.4228)^2=0.00595984 .
```

Let $`H_2(t)=-t\log_2 t-(1-t)\log_2(1-t)`$, with $`H_2(0)=H_2(1)=0`$. Fix $`0<\eta<\gamma`$. On a set of primes of relative natural density one, every $`x\in\mathbb F_p^\times`$ with $`K_2(x)\le D(p)`$ admits a monic irreducible unit polynomial $`P`$ of degree less than $`n`$, with $`P(x)=0\bmod p`$ and $`M(P)<(3\sqrt3/2)^{1/2}`$, having both properties below. Write $`\alpha`$ for a root of $`P`$.

1. Suppose a nonzero polynomial $`F`$ of degree less than $`n`$ has coefficients in $`\{-1,0,1\}`$, with $`a`$ positive and $`b`$ negative coefficients. If $`F(x)=0`$ and
   ```math
      (a+b)H_2\big(a/(a+b)\big)\le(\gamma-\eta)n,                         \tag{1}
   ```
   then $`P\mid F`$ over the integers. This permits arbitrarily many terms of one sign when the other sign is absent. When $`\mathrm{ord}_p(x)>n^2`$, the common factor $`P`$ is nontorsion. Thus if the observed returns in (1) have no common nontorsion factor of the indicated measure reducing at $`x`$, then $`K_2(x)>D(p)`$ and $`|S_n(x)|>D(p)`$ at such a high-order mark.
2. For all but a fraction $`p^{-\gamma+o(1)}`$ of the fair words, every word sharing their modular endpoint also shares their algebraic endpoint. The same exceptional proportion holds if the algebraic endpoint is sampled uniformly from the distinct values in $`S_n(\alpha)`$. In particular
   ```math
    1-p^{-\gamma+o(1)}\le\frac{|S_n(x)|}{|S_n(\alpha)|}\le1,\qquad
    0\le H(W(\alpha))-H(W(x))\le n p^{-\gamma+o(1)},                      \tag{2}
   ```
   where $`W`$ is a fair binary word and $`H`$ denotes Shannon entropy in nats. Each good word has its exact algebraic fiber on every subset of the original coordinates simultaneously.

Two observable consequences use just the cardinalities of shorter binary supports. Two coprime prefix lengths with odd support size force $`K_2(x)>D(p)`$. At a mark of order greater than $`n^2`$, a single odd support at any power-of-two prefix length forces $`\ln(2K_2(x))\ge n I(0.2139)`$, and a power-of-three prefix gives $`nI(0.2852)`$. The increasing finite atom function $`I`$ is given below. Both conclusions hold on the same density-one set of primes.

These conclusions concern the original consecutive powers alone. The arithmetic assumption in the lower bound of part 1 is a test on the common factors of the actual observed returns. It remains open whether the original words grow at a uniform exponential rate at all high-order marks on density-one primes.

## Bounding the number of possible algebraic values

On a dyadic interval $`X<p\le2X`$ put $`L=\ln X`$. Off $`o(X/L)`$ exceptional primes, the averaged resultant inverse at this threshold gives a marked monic irreducible unit $`P`$ of degree $`d<n`$ with native fair collision probability at least $`1/(2K_2(x))`$. The finite atom bound gives $`M(P)<(3\sqrt3/2)^{1/2}`$ and the list of all polynomials with these degree and measure bounds has size at most $`\exp(CL/\ln L)`$. Both widths occurring on the dyad are included. The inverse also applies at low order upon allowing cyclotomic factors. If $`P`$ is cyclotomic of degree $`d`$, the order of $`x`$ divides its conductor and has Euler totient at most $`d<n`$, hence is less than $`n^2`$ for large $`n`$. [Square-root inverse and catalogue bound](when-the-traces-of-a-high-order-multiplier-force-square-root-binary-growth.md#the-algebraic-source-at-the-square-root-threshold)

Let $`Y=|S_n(\alpha)|`$ and let $`B`$ be a largest algebraic binary fiber. Its proportion is at least the fair collision probability, so $`\log_2|B|/n\ge1/2+o(1)`$. Take a set $`A`$ of one binary representative for each algebraic endpoint. The ordinary integer coordinatewise sum of a pair in $`A\times B`$ determines both words. Its algebraic value determines the member of $`A`$ after subtracting the common endpoint of $`B`$ and coordinatewise subtraction then determines the member of $`B`$. The unbalanced uniquely decodable code pair theorem gives

```math
  \frac{\log_2|B|}{n}\le0.4228+\sqrt{1-\frac{\log_2Y}{n}},
  \qquad Y\le X^{1-\gamma+o(1)} .                                        \tag{3}
```

The rate inequality applies to each finite pair by taking Cartesian powers. The error in (3) is uniform over the eligible algebraic labels. [Austrin, Kaski, Koivisto and Nederlof](https://arxiv.org/abs/1605.00462) · [Code pair for a native endpoint and a full fiber](how-large-the-integer-carries-for-powers-of-one-plus-a-slow-multiplier-must-be.md#ordinary-words-of-unrestricted-weight-and-the-original-collision-probability)

## Comparing one specified fiber to every other endpoint

Fix a label and a width on the dyad. Two different algebraic endpoints have canonical binary representatives whose difference $`G`$ has signed coefficients and degree less than $`n`$. Its nonzero integer resultant with $`P`$ satisfies

```math
     \ln |\mathrm{Res}(P,G)|\le d\ln n+n\ln M(P).                         \tag{4}
```

Indeed at each root $`z`$ of $`P`$, $`|G(z)|\le n\max(1,|z|)^{n-1}`$. Every prime on the dyad where the pair coincides at any reduction divides this resultant. There are at most $`(d\ln n+n\ln M(P))/L`$ such primes and at most $`d`$ root residues per prime. Thus each unequal pair accounts for at most $`\mathrm{poly}(n)`$ marked reductions.

Prescribe at most $`2^{(\gamma-\eta/2)n}`$ reference words per width, before choosing the prime and its marked residue. A label satisfying (3) has at most $`2^{(\gamma-\eta/2)n}Y`$ pairs consisting of a reference endpoint and an unequal algebraic endpoint. Discard the primes at which any such pair for any eligible label coincides. By (3), (4), and the catalogue size, their number is at most $`X^{1-\eta/2+o(1)}=o(X/L)`$. At each remaining prime, every reference word has exactly its algebraic fiber, with no restriction on the competing word.

To choose the reference words, fix $`s=a+b\ge1`$. A word can be the first endpoint of a difference having prescribed $`a`$ plus and $`b`$ minus sites if it is zero on the plus sites and one on the minus sites. The signs are oriented so that adding the difference gives another binary word. Independent Bernoulli bits of mean $`b/s`$ meet the requirements with probability

```math
       (a/s)^a(b/s)^b=2^{-sH_2(a/s)}.
```

For an empty sign class the appropriate constant word works. There are at most $`3^n`$ sign assignments. A list of $`\lceil(n\ln3+1)2^{sH_2(a/s)}\rceil`$ independent words misses none of them with positive probability, by the union bound. Fix one successful list per $`(a,b)`$ satisfying (1). Their union has cardinality at most $`\mathrm{poly}(n)2^{(\gamma-\eta)n}`$, within the fiber budget for large $`n`$. Every signed modular return in (1) now touches a reference word, hence vanishes at $`\alpha`$. Irreducibility and monicity of $`P`$ give $`P\mid F`$ in $`\mathbb Z[T]`$. On a single specified support of size $`s`$, one reference word can witness at most one of the $`\binom{s}{a}`$ oriented sign assignments. Thus the exponent $`sH_2(a/s)`$ in the number of reference words is optimal up to an additive $`O(\ln(n+1))`$ in its base-two logarithm.

## Comparing a random fiber to every other endpoint

Let $`\sigma`$ be uniform on the $`Y`$ distinct algebraic endpoints, and let $`\mu`$ be the law of the value at $`\alpha`$ of a fair binary word. For a root $`z`$ of $`P`$ at a prime $`p`$, let $`e_{P,p,z}(\lambda)`$ be the probability that two independent endpoint samples from $`\lambda,\sigma`$ differ algebraically and agree under $`\alpha\mapsto z`$. Use $`\lambda=\mu,\sigma`$. By averaging (4) over the two samples, the sum of $`e_{P,p,z}(\lambda)`$ over all marked reductions on the dyad is at most $`\mathrm{poly}(n)`$. Summing both choices, both widths, and all catalogue labels costs at most $`\exp(C_1L/\ln L)`$. Markov's inequality discards $`o(X/L)`$ primes and gives, for the sum at every remaining prime,

```math
      \sum_{P,z,\lambda}e_{P,p,z}(\lambda)
          \le X^{-1}\exp\big((C_1+1)L/\ln L\big).                        \tag{5}
```

A bad algebraic endpoint has an unequal algebraic competitor mapping to its modular value. Conditional on sampling this endpoint under $`\lambda`$, the second sample from $`\sigma`$ hits a competitor with probability at least $`1/Y`$. Equations (3) and (5) therefore bound the bad mass by $`p^{-\gamma+o(1)}`$ for each law. Under $`\sigma`$ this proves the support ratio in (2). Under $`\mu`$ the conditional entropy of an algebraic endpoint given its modular value is zero at every singleton fiber and at most $`\ln Y`$ elsewhere. This proves the entropy bound.

If a word has its exact fiber, then restricting it to any coordinate set preserves this property for words on that set. Any modular competitor there extends to the whole word by adjoining the discarded coordinates of the original word. Its difference from the original word has the same evaluations before and after extension. Consequently the fair error estimate applies to every restriction using the very same exceptional set of full words. For fixed $`0<\rho<1/2`$ with $`H_2(\rho)<\gamma`$, the fraction of words within Hamming distance $`\rho n`$ of any bad word is at most $`p^{-\gamma+H_2(\rho)+o(1)}`$, by the ordinary volume bound for a Hamming ball. Outside this set even all such perturbations and their coordinate restrictions have their exact fibers.

## Reading the common factor from the parity of subset-sum counts

For a mask $`I\subseteq\{0,\ldots,n-1\}`$ put $`E_I(T)=\sum_{i\in I}T^i`$, and let $`S_I(x)`$ be its set of binary sums. Prescribe a family of at most $`2^{(\gamma-\eta)n}`$ masks for each width before choosing the prime and its mark. Off $`o(X/L)`$ further primes, at every eligible slow mark one has

```math
  |S_I(x)|\ \text{odd}\quad\Longrightarrow\quad
       \overline P\mid \overline E_I\quad\text{in }\mathbb F_2[T]         \tag{6}
```

simultaneously for all its masks. Overbars denote coefficient reduction modulo two. This works regardless of the balance of signs in the witnessing collision.

Indeed, reflection $`s\mapsto E_I(x)-s`$ permutes the support. Since $`p`$ is odd, the support has odd size precisely when it contains the fixed point $`E_I(x)/2`$. This is equivalent to $`2V(x)-E_I(x)=0`$ for some binary word $`V`$ supported on $`I`$. For fixed $`I`$, the polynomials $`2V-E_I`$ have at most $`Y`$ distinct algebraic values. Choose one representative per nonzero algebraic value. Each satisfies the coefficient bound in (4), so the cost of testing all such values, all masks and all eligible labels is $`X^{1-\eta+o(1)}`$ dyadic primes. At a remaining prime, every zero signed reading on a prescribed mask vanishes at $`\alpha`$, giving $`P\mid 2V-E_I`$ over the integers. This proves (6). In particular the masks in the family for which the support is odd have a common polynomial divisor of degree at least $`d=\deg P`$ over $`\mathbb F_2`$, provided there is a nonempty such mask.

For the family of all $`n`$ nonempty prefixes, this gives a criterion using only the integers $`|S_m(x)|`$. Define $`t`$ to be the order of $`T`$ in the unit group of the finite ring $`\mathbb F_2[T]/((T-1)\overline P)`$. This order exists because $`P(0)=\pm1`$. Equation (6) at a prefix of odd support size and length $`m`$ says that $`(T-1)\overline P`$ divides $`T^m-1`$. Hence

```math
    |S_m(x)|\ \text{odd}\quad\Longrightarrow\quad t\mid m,\qquad t\ge d+1. \tag{7}
```

The degree bound follows from divisibility of $`T^t-1`$. Two coprime prefix lengths whose binary supports both have odd cardinality therefore imply $`K_2(x)>D(p)`$ at every mark on the stated density-one set. More generally the same conclusion follows when any nonempty collection of odd-support lengths has gcd one, or when the polynomials of a collection of prescribed odd-support masks have gcd one over $`\mathbb F_2`$. These tests use only the support counts.

If the nonempty list of odd-support prefix lengths has gcd $`g\ge2`$, a slow mark has $`d\le g-1`$. When $`\mathrm{ord}_p(x)>n^2`$, Dobrowolski's lower bound for nontorsion units and the finite atom inequality $`n I(\ln M(P))\le \ln(2K_2(x))`$ give, for an absolute $`c>0`$ and all sufficiently large primes in the density-one set,

```math
   \ln(2K_2(x))\ge
       c n\left(\frac{\ln\ln(3g)}{\ln(3g)}\right)^3 .                    \tag{8}
```

Here $`I(H)/H`$ is bounded below on $`0<H\le\ln((3\sqrt3/2)^{1/2})`$, including the limit one at zero. The finitely many small degrees are covered by decreasing $`c`$. If $`K_2(x)>D(p)`$, (8) follows directly from the threshold, with a further absolute adjustment. Thus a bounded gcd gives a positive original-word exponent independent of the largest observed odd-support length. The case in which every nonempty prefix support is even is left open by this criterion. [Dobrowolski's lower bound](https://doi.org/10.4064/aa-34-4-391-401) · [Finite atom inequality](when-the-traces-of-a-high-order-multiplier-force-square-root-binary-growth.md#the-algebraic-source-at-the-square-root-threshold)

## A single odd support at a prime-power length

Let the mark have order greater than $`n^2`$, so the source $`\alpha`$ is nontorsion. Whenever (7) holds, the definition of $`t`$ gives $`\alpha^t-1\in 2\mathbb Z[\alpha]`$. This follows by reducing the monic quotient presentation $`\mathbb Z[\alpha]=\mathbb Z[T]/(P)`$ modulo two. Also $`\alpha^t+1\in 2\mathbb Z[\alpha]`$, so the nonzero $`\alpha^{2t}-1`$ belongs to $`4\mathbb Z[\alpha]`$. Its absolute field norm is at least $`4^d`$. On the other hand $`|z^{2t}-1|\le2\max(1,|z|)^{2t}`$ at every conjugate. Therefore

```math
       H=\ln M(P)\ge\frac{d\ln2}{2t}.                                   \tag{9}
```

This yields a fixed positive binary growth exponent from a single odd support at **any power of two**. If $`m=2^k`$ then (7) gives $`t\mid 2^k`$. Over $`\mathbb F_2`$ this forces $`\overline P=(T-1)^d`$. The order $`t`$ is the least power of two at least $`d+1`$, whence $`t\le2d`$. In particular $`H\ge(\ln2)/4`$. Using the finite atom bound at a slow mark, and the threshold itself at a faster mark, gives

```math
    |S_{2^k}(x)|\ \text{odd for some }2^k\le n
       \quad\Longrightarrow\quad
    \ln(2K_2(x))\ge n I\big((\ln2)/4\big).                              \tag{10}
```

Here $`I`$ is the finite atom function $`\displaystyle I(H)=\sum_{j\ge1}(1-e^{-2H})^j/[2j(2j-1)]`$, and $`I((\ln2)/4)<(\ln2)/2`$, as follows from $`I(H)\le H`$. For the latter inequality put $`s=1-e^{-2H}`$ and compare $`\sum_{j\ge1}s^j/(2j(2j-1))`$ to $`\sum_{j\ge1}s^j/(2j)=H`$.

For an odd prime $`q`$, write $`f=\mathrm{ord}_q(2)`$, $`b=v_q(2^f-1)`$, and $`c_q=f/q^b`$. If $`m`$ is a power of $`q`$, then $`t=q^j`$ for some $`j\ge1`$, since $`t\ge d+1`$. The polynomial $`(T-1)\overline P`$ divides the squarefree polynomial $`T^t-1`$. The orders of its roots have lcm $`t`$, so one of them has exact order $`q^j`$ and is a root of $`\overline P`$. Its degree over $`\mathbb F_2`$ is $`\mathrm{ord}_{q^j}(2)=f q^{\max(0,j-b)}`$, which is at least $`c_qt`$. The order identity follows by expanding the $`q`$-th power of $`1+q^b u`$ for $`q\nmid u`$, which increases the valuation of the difference from one by exactly one, while exponents coprime to $`q`$ preserve that valuation. Thus (10) holds at odd $`q`$-power lengths with $`(\ln2)/4`$ replaced by $`c_q(\ln2)/2`$. For $`q=3`$, $`c_3=2/3`$, giving $`I((\ln2)/3)`$. If the observed length itself is an odd prime $`r`$, then $`t=r`$, giving the possibly stronger argument $`(\ln2)\mathrm{ord}_r(2)/(2r)`$ inside $`I`$.

A bounded extra factor in the length also preserves a positive exponent. If $`m\mid Bq^k`$ for fixed $`B,q`$, put $`q^j`$ equal to the $`q`$-part of $`t`$. Then $`t/q^j\le B`$. For odd $`q`$ and $`j>0`$, some root of $`(T-1)\overline P`$ has order divisible by $`q^j`$, since multiplicities of irreducibles can only contribute a power of two to $`t`$. Its degree is at least $`\mathrm{ord}_{q^j}(2)`$. For $`q=2`$ and $`j>0`$, some root of $`(T-1)\overline P`$ has multiplicity greater than $`2^{j-1}`$, and this polynomial has degree $`d+1`$. For $`j=0`$ use $`d\ge1`$. These facts give $`d/t\ge c_q/B`$, with $`c_2=1/2`$, in all cases. Equations (9) and (10) now use $`c_q(\ln2)/(2B)`$ as the argument of $`I`$.

The auxiliary polynomial $`A(Z)=(Z^2-1)^3(Z^4-1)`$ improves the factor $`(\ln2)/2`$ in (9) to $`(\ln5)/4`$. Put $`v=\alpha^t`$. Because $`v^2-1`$ is divisible by four and $`v^2+1`$ by two, $`A(v)`$ is a nonzero multiple of $`2^9`$ in $`\mathbb Z[\alpha]`$. On $`|z|=1`$, write $`z^2=e^{i\theta}`$. Then

```math
 |A(z)|=32|\sin(\theta/2)|^4|\cos(\theta/2)|
          \le \frac{512}{25\sqrt5},
```

by maximizing at $`\sin^2(\theta/2)=4/5`$. The same bound holds for $`|A(z)|/\max(1,|z|)^{10}`$ everywhere, by the maximum modulus principle applied to $`A`$ and its reversal. Taking field norms gives $`2^{9d}\le (512/(25\sqrt5))^d M(P)^{10t}`$. Consequently the arguments in (10) improve to $`(\ln5)/8`$ for powers of two and $`(\ln5)/6`$ for powers of three. The resulting exponents in $`\log_2 K_2(x)`$ are respectively $`I((\ln5)/8)/\ln2`$ and $`I((\ln5)/6)/\ln2`$, with an additive loss of at most one bit.

This auxiliary polynomial and its maximum are those of Borwein, Dobrowolski and Mossinghoff. Their estimate can be strengthened here by constructing an odd-coefficient multiple at the actual period $`t`$. Since $`\overline P`$ divides $`1+T+\cdots+T^{t-1}`$, lift the monic quotient over $`\mathbb F_2`$ to a monic $`Q\in\mathbb Z[T]`$. Then $`PQ`$ has degree $`t-1`$ and every coefficient is odd. The height theorem of Garza, Ishak, Mossinghoff, Pinner and Wiles applies to its nontorsion root $`\alpha`$, giving $`H/d\ge0.427800/t`$. Thus one may use $`I(0.2139)`$ for powers of two and $`I(0.2852)`$ for powers of three. In general the right side from the slow-mark case is $`nI(0.427800\,d/t)`$. For the fast-mark case use the smaller of this bound and $`\ln(2D(p))`$ when needed. [Borwein, Dobrowolski and Mossinghoff, Corollary 3.4](https://annals.math.princeton.edu/wp-content/uploads/annals-v166-n2-p02.pdf#page=8) · [Garza et al., Theorem 1](https://www.numdam.org/articles/10.5802/jtnb.721/)

At a root of the plastic polynomial $`P(T)=T^3-T-1`$, the period criterion (7) determines the odd-support lengths exactly. The irreducible cubic $`\overline P=T^3+T+1`$ has roots of order seven, hence $`t=7`$. Moreover

```math
   (T^3-T-1)(T^3+T^2+1)=T^6+T^5-T^4-T^3-T^2-T-1 .
```

Concatenating this signed return gives a return at every positive multiple of seven. For all sufficiently large $`p`$ and every root $`x`$ of $`P`$ modulo $`p`$, a signed word of length at most $`n=\lfloor\log_2 p\rfloor`$ vanishes at $`x`$ precisely when it vanishes at the plastic root $`\theta`$. An unequal evaluation would give a nonzero resultant of absolute value at most $`n^3\theta^n<p`$, since $`M(P)=\theta<2`$. Thus the modular odd-support prefix lengths are exactly $`7,14,\ldots,7\lfloor n/7\rfloor`$ at these marks.
