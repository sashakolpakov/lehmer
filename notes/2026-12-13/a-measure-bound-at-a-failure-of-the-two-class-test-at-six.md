# A measure bound at a failure of the two-class test at six

Let $p$ be prime, set $n=\lceil\log_2p\rceil$ and $a=\lfloor\log_2 n\rfloor$, and suppose $x$ has multiplicative order at least $n$ in the prime field. For $2\le k\le a$, put $m=\lfloor a/k\rfloor$. Write $\Sigma_m(z)$ for the set of distinct subset sums of $1,z,\ldots,z^{m-1}$, including zero. The two-class test asks for
```math
               |B+xB|^4>|B|^5,\qquad B=\Sigma_m(x^k).
```
A failure at any width lifts to a nontorsion algebraic unit $\alpha$ with $\mathbb Q(\alpha)=\mathbb Q(\alpha^k)$. We prove that its multiplicative Mahler measure satisfies
```math
                      M(\alpha)^k<263/100.
```
In particular, a single failure at $k=6$ forces $M(\alpha)<1.17488$ and degree at least 56. The test passes for every eligible multiplier when $6\le a\le557$ and $k=6$. Whether it passes at every sufficiently large prime for this fixed stride remains open. [Definition, prime-to-unit lifting and equivalence of the two-class test](a-single-sumset-test-on-the-residue-classes-of-the-original-powers.md#keeping-just-two-of-the-residue-classes)

## A collision estimate at every width

Let $\beta$ be an algebraic integer of degree $d$, put $B=\Sigma_m(\beta)$, and take any nonzero $\alpha$ in a number field containing $\beta$. For $s>0$ write $\Theta(s)=\sum_{z\in\mathbb Z}e^{-s z^2}$ and put $t_+=\max(t,0)$. Then
```math
 |B+\alpha B|\ \ge\ (8/3)^m\,
 \Theta\!\left(M(\beta)^2\ln(3/2)\right)^{-(m-d)_+}.                 \tag{1}
```

To prove (1), let $U,V,U',V'$ be sums of four independent fair binary words on the $m$ powers of $\beta$. Let $\nu(t)=\Pr(U-U'=t)$. Multiplication by $\alpha$ permutes the field, so Cauchy–Schwarz gives
```math
 \Pr(U+\alpha V=U'+\alpha V')=\sum_t\nu(t)\nu(-t/\alpha)
 \le\sum_t\nu(t)^2=\Pr(U+V=U'+V').
```
Cauchy–Schwarz on the support of $U+\alpha V$ bounds its collision probability below by $1/|B+\alpha B|$. In the last probability on the display, the independent coefficient differences have mass $b(0)=3/8$, $b(\pm1)=1/4$, $b(\pm2)=1/16$. At every integer $v$ one has $b(v)\le(3/8)(2/3)^{v^2}$. The only further nonzero entries to check after $0,\pm1$ are $v=\pm2$, where $(3/8)(2/3)^4=2/27>1/16$.

Let $f$ be the monic minimal polynomial of $\beta$. The integer coefficient vectors of polynomials of degree below $m$ vanishing at $\beta$ form a lattice $\Lambda$. For $m\le d$ it consists of zero. For $m>d$ it has an integral basis $f,Tf,\ldots,T^{m-d-1}f$, by division by the monic polynomial $f$. Subtracting any real combination of earlier shifts from $T^j f$ leaves a product $fQ$ with $Q$ monic. The Euclidean coefficient norm of $fQ$ is at least its Mahler measure, by Parseval and the arithmetic-geometric mean inequality on the circle. Multiplicativity and $M(Q)\ge1$ give $`\|fQ\|_2\ge M(\beta)`$. Each Gram–Schmidt length of this ordered basis is therefore at least $M(\beta)$. [Shift lattice and its Gaussian mass](how-many-original-power-positions-survive-deleting-disjoint-signed-returns.md#a-bound-for-all-supports-at-once)

In Gram–Schmidt coordinates, fix the coefficients of the later basis vectors and sum the first coefficient over the integers. Its factor is a shifted one-dimensional Gaussian sum. Poisson summation bounds this by its value at shift zero, since all Fourier coefficients of a centered Gaussian are positive. Repeating in basis order gives
```math
 \sum_{v\in\Lambda}(2/3)^{\|v\|_2^2}
 \le\Theta\!\left(M(\beta)^2\ln(3/2)\right)^{(m-d)_+}.
```
The ordinary two-word collision probability is $\sum_{v\in\Lambda}\prod_i b(v_i)$. Combining these inequalities proves (1).

At a failed prime comparison the lift preserves both cardinalities and $\beta=\alpha^k$ generates the same field as $\alpha$. Thus $d=\deg\alpha$ and $M(\beta)=M(\alpha)^k$. In particular the measured denominator satisfies
```math
 \frac54\frac{\ln|B|}{m}
 \ \ge\ \ln(8/3)-
 (1-d/m)_+\ln\Theta\!\left(M(\beta)^2\ln(3/2)\right).                 \tag{2}
```

## Exact cutoffs

Write $D(v)=1+2v/(1-v^3)$ for $0<v<1$. For integers $j\ge1$, $j^2\ge1+3(j-1)$. Hence $\Theta(-\ln v)\le D(v)$. All numerical comparisons used below are the following rational inequalities:
```math
 \begin{aligned}
 v&=60534/10^6, &v^{10000}&>(2/3)^{69169},
 &\left(\frac8{3D(v)}\right)^{4}&>32,
 \\ w&=6119/10^5, &w^{64}&>(2/3)^{441},
 &(8/3)^{400}&>2^{500}D(w)^{396},
 \\ &&(117488/100000)^6&>263/100.
 \end{aligned}
```
Each follows by clearing positive denominators and comparing integers. If $M(\beta)\ge263/100$, the first row bounds the theta factor in (1) by $D(v)$, so $|B+\alpha B|>2^{5m/4}\ge|B|^{5/4}$. If $M(\beta)\ge21/8$ and $m\le100d$, the second row gives the same strict inequality since $(m-d)_+\le99m/100$. Hence a failure with $M(\beta)\ge21/8$ requires $m>100d$.

At $k=6$, the last comparison gives $M(\alpha)<1.17488$. Smyth's nonreciprocal bound and the degree-by-degree minima through 54 of Mossinghoff, Rhin and Wu imply that $\alpha$ is reciprocal of even degree $d\ge56$. In particular the range $M(\alpha)^6\ge21/8$ requires $m>5600$ at a failure. For sufficiently large $a$, Voutier's lower bound on $\ln M(\alpha)$ at degree $d<a$ also gives success simultaneously at every integer $k$ from $(4\ln(263/100)+\epsilon)(\ln a/\ln\ln a)^3$ through $a$, for each fixed $\epsilon>0$. [Smyth](https://doi.org/10.1112/blms/3.2.169) · [Mossinghoff, Rhin and Wu, Theorem 1](https://doi.org/10.1080/10586458.2008.10128872) · [Voutier, main theorem](https://arxiv.org/abs/1211.3110)

## A degree bound from independent blocks

For a multiset of vectors in a rational vector space, suppose the positions partition into independent blocks of positive lengths $l_1\ge\cdots\ge l_h$. Put $`q_i=1+\#\{s:l_s\ge i\}`$. The set of distinct subset sums has size at least $\prod_{i=1}^{l_1}q_i$.

Induct on the total number of positions, with the empty product equal to one. Choose $v$ in a shortest block of length $L$. After deleting it, only $q_L$ decreases, by one, with missing factors interpreted as one. In the quotient by $\mathbb Qv$ the surviving vectors contain an independent block of length $l_s-1$ from each original block, since quotienting by a line reduces rank by at most one. In the chosen block its $L-1$ surviving vectors are independent in the quotient. Induction in that quotient gives at least $\prod_{i=2}^{l_1}q_i$ occupied cosets. In each occupied coset a finite set gains at least one new point upon adjoining its translate by $v$. Since $q_L=q_1=h+1$, the number of gained points is at least the entire decrease in the induction bound after deletion. This proves the claim.

Apply the bound to both copies of $1,\beta,\ldots,\beta^{m-1}$, multiplying the second copy by $\alpha$. Each consecutive segment of $d$ or fewer powers in either copy is independent. Writing $m=rd+j$, $0\le j<d$, gives
```math
               |B+\alpha B|\ \ge\ (2r+1)^{d-j}(2r+3)^j.                 \tag{3}
```
Let $P$ be the linear interpolation of $P(r)=\ln(2r+1)$ at nonnegative integers. The logarithm of (3) is $dP(m/d)$. Concavity and $P(0)=0$ imply that $P(s)/s$ decreases. At $m/d=92/56$, the strict inequality $3^{80}5^{144}>2^{460}$ gives $P(m/d)/(m/d)>(5/4)\ln2$. It follows that whenever $d\ge56$ and $m\le92$, the two-class test passes. Combined with the degree obstruction this proves success for $6\le a\le557$ at stride six. The dimension and measure inequalities leave the case of larger widths and smaller measures open.

## Accepting a completely dissociated residue class

Consider the following alternative at the same prime and stride:
```math
                 |B|=2^m\qquad\text{or}\qquad |B+xB|^4>|B|^5.              \tag{4}
```
A full $B$ gives $m$ original positions with distinct sums. The existence of one fixed $k\ge2$ satisfying (4) at every sufficiently large prime and every eligible multiplier is equivalent to a uniform positive fraction in the weighted selection problem.

Indeed a uniform fraction gives a fixed stride passing the strict two-class comparison everywhere by the earlier equivalence. Conversely, fix $k$ and suppose there is a nontorsion unit of logarithmic measure $0<H\le\ln(7/5)/k$. The small-unit construction gives a unit $\alpha$ of the same measure whose positive powers generate its field, and a positive proportion of reducing primes in every sufficiently large dyad on which the two-class comparison fails. For $\beta=\alpha^k$, the native embedding count gives
```math
                    |\Sigma_m(\beta)|\le C_\beta m^{\deg\beta}e^{mkH}.
```
Here $e^{kH}\le7/5<2$, so the denominator has a genuine binary collision for every sufficiently large $m$. It has one at each of these reducing primes as well. Thus success of (4) for one fixed stride implies $H>\ln(7/5)/k$ for every nontorsion unit. The earlier selection bound then gives a uniform dissociated fraction of at least $0.67/\lceil k\ln23/(2\ln(7/5))\rceil$. [Small-unit construction and uniform selection bound](a-single-sumset-test-on-the-residue-classes-of-the-original-powers.md#why-a-fixed-number-of-residue-classes-suffices)

At any individual failure of (4), a nonzero signed polynomial of degree below $m$ vanishes at the lifted $\beta$. Its leading term at any complex modulus $R\ge2$ strictly dominates the sum of the moduli of the earlier terms. Reversing the polynomial, after removing any monomial factor, gives the same assertion for $\beta^{-1}$. Consequently all conjugate moduli of $\alpha$ lie strictly between $2^{-1/k}$ and $2^{1/k}$, in addition to (2).

For (4), **five is the first stride left open**. Let $\rho$ be the degree-ten Salem root used for the original comparison, with $1.176<\rho<1.177$. The integer comparisons $1177^4<2\cdot1000^4$ and $1176^5>2\cdot1000^5$ give $\rho^4<2<\rho^5$. For $2\le k\le4$, the original example fails the strict two-class comparison on a positive proportion of primes in every sufficiently large dyad. Its denominator also has a collision at every sufficiently large native width, by the embedding count with $M(\rho^k)=\rho^k<2$. These collisions descend to the same primes. At five, every native denominator digit word is distinct by dominance in the real embedding. [Degree-ten polynomial, isolating interval and reducing primes](a-single-sumset-test-on-the-residue-classes-of-the-original-powers.md#why-six-is-the-first-open-choice)

The same success at five holds at every native width for each $\alpha$ such that $\alpha^l=\rho$ and $[\mathbb Q(\alpha):\mathbb Q(\rho)]=l$. If $5\mid l$, the tower law and the upper bounds $[\mathbb Q(\alpha):\mathbb Q(\alpha^5)]\le5$ and $[\mathbb Q(\alpha^5):\mathbb Q(\rho)]\le l/5$ force the first degree to equal five. The two classes are then independent over $\mathbb Q(\alpha^5)$, giving $|B+\alpha B|=|B|^2$. If $5\nmid l$, group the exponents $5j$ of the first class modulo $l$. Within each occupied residue their indices $j$ are spaced by $l$. After factoring out the first power in that residue, the successive scalars have ratio $\rho^5>2$, so all binary sums of those scalars are distinct. The elements $1,\alpha,\ldots,\alpha^{l-1}$ are independent over $\mathbb Q(\rho)$, hence these distinct sums combine independently across residues and give $|B|=2^m$. For each fixed such $\alpha$, the native equality pattern transfers to all sufficiently large scalar reductions at the specified prime widths by the signed-word norm bound. This covers all radicals satisfying the displayed full-degree hypothesis.

## Two expanding conjugates at a failed alternative

Suppose $\Sigma_m(\alpha^k)$ has a binary collision for some $m$. If $R_1\ge R_2>1$ are the two largest expanding conjugate moduli of $\alpha$, counted with multiplicity, then every width $b\ge1$ satisfies
```math
       |\Sigma_b(\alpha^k)+\alpha\Sigma_b(\alpha^k)|
                   \ge (R_1R_2)^{kb}.                                       \tag{5}
```
The same bound applies using the two largest expanding moduli of $\alpha^{-1}$. In particular a failure of (4) with two expanding conjugates requires $(R_1R_2)^k\le |B|^{5/(4m)}<2^{5/4}$. Each nonreal conjugate of modulus greater than one occurs with its complex conjugate. Applying (5) on both sides of the unit circle shows that every nonreal conjugate modulus lies strictly between $2^{-5/(8k)}$ and $2^{5/(8k)}$. At five the upper endpoint is $2^{1/8}=1.0905077\ldots$.

Choose the two conjugates attaining $R_1,R_2$, preferring a complete complex conjugate pair in a tie. Use one real axis for each real embedding and one real plane for each nonreal pair involved. Write $T$ for multiplication by the inverse of the selected conjugates of $\beta=\alpha^k$ and $C$ for multiplication by the conjugates of $\alpha$ on this real vector space. Put $v=1$ in every embedding coordinate and let
```math
 F=\left\{\sum_{j\ge0}e_jT^jv:e_j\in\{0,1\}\right\}.
```
In a finite binary collision at $\beta$, divide by the largest differing power and reverse both words. The resulting equality between two finite sums for $T$ starts with different digits. It gives an intersection of $TF$ and $v+TF$, and prepending any common word gives the same intersection between the two children of that cylinder. The coding map therefore has path-connected image. Choose a path in $F$ from $0$ to $v$. Its image under $C$ is a path in $CF$ from $0$ to $Cv$. [Hare and Sidorov, Lemma 1.7](https://arxiv.org/pdf/1506.08714#page=3)

There is a real projection $P$ onto two coordinates for which $Pv$ and $PCv$ are independent. For two real embeddings this follows from the distinct conjugates of $\alpha$. For a complete complex pair it follows from the nonzero imaginary part of the conjugate of $\alpha$. The only remaining choice of the two largest moduli, with the tie convention, uses a real embedding and one member of a complex pair. Keep the real axis and the imaginary component of the complex coordinate. The projected vectors are then $(1,0)$ and $(\sigma_{\rm real}\alpha,\Im\sigma_{\rm complex}\alpha)$, with nonzero determinant. This choice uses the full complex plane before projection, including when $T$ acts there by a rotation.

Modulo the lattice spanned by $Pv$ and $PCv$, the sum of the two projected paths defines a map from the two-torus to itself. The two generators map to the two displayed lattice generators. In these bases the map is homotopic to the identity by interpolating each lifted path with its endpoint segment, so it has degree one and is onto. The compact set $P(F+CF)$ therefore has positive area. [Volume from sums of paths](../../research/lehmer-mahler-measure/mixed-volumes-and-independent-blocks-of-binary-powers.md#a-volume-bound-from-paths)

At depth $b$ the projected set is covered by at most $N_b=|\Sigma_b(\beta)+\alpha\Sigma_b(\beta)|$ translates of $P T^b(F+CF)$, by reversal and multiplication by $\beta^{b-1}$ on the translation vectors. The area of each cylinder is bounded above by $c(R_1R_2)^{-kb}$ with $c$ independent of $b$. For two real axes each bounding interval contracts by its own factor. For a complete complex pair use the enclosing disk. For a real axis and a split pair, use the real interval and the diameter of the full rotated disk in the complex plane. Thus $N_b\ge c'(R_1R_2)^{kb}$ with $c'>0$. Concatenating words gives $N_{tb}\le N_b^t$. Apply the volume lower bound at $tb$ and take $`t`$th roots to obtain (5) with constant one.

Reversing both binary streams gives the same cardinality for $\alpha^{-1}$, since $\Sigma_b(\beta^{-1})=\beta^{-(b-1)}\Sigma_b(\beta)$ and multiplication by $\alpha^{-1}$ exchanges the two summands up to a scalar. The denominator collision also survives reversal, proving the inverse assertion.
