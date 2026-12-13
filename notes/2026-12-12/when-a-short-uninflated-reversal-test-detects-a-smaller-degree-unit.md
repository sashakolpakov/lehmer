# When a short uninflated reversal test detects a smaller-degree unit

Let $P$ be a reciprocal irreducible monic polynomial of a nontorsion unit, $d=\deg P$, $H=\log M(P)$, and $R=|\mathrm{disc}(P)|^{1/d}$. A polynomial is primitive in its exponents when it is not a proper power substitution. For the difference $F$ of two independent fair binary words, let $J(F)$ be the monic gcd with its reversal after deleting powers of the variable and cyclotomic factors, retaining multiplicities. Specifying $J(F)$ requires $F\ne0$. [Two-word construction](what-a-binary-difference-and-its-reversal-isolate.md)

Fix $c_0>0$. For every such $P$ with $R\ge c_0d$ and $H$ sufficiently small, set $L=\log(1/H)$ and $n=\lceil3d/H\rceil$. There is a constant $C=C(c_0)$ such that at least one of the following holds.

- At width $n$, the two ordinary masks isolate the original $P$ with $\Pr(J(F)=P)\ge\exp[-dL-Cd]$.
- There is a reciprocal nontorsion irreducible unit polynomial $Q_0$, primitive in its exponents, with $\deg Q_0\le Cd/L$ and $\log M(Q_0)\le C H L$.

The second conclusion can be localized. For **every** nonzero fixed first $P$-collision of width $\lfloor n/3\rfloor$, all nontorsion excess factors that survive a fresh longer $P$-collision with conditional probability greater than $e^{-d}$ satisfy these degree and measure bounds before removing any power substitution. The probability that any excess factor outside the bounds survives is $O(ne^{-d})$. This statement includes a repeated copy of $P$ as an excess factor. It rules that copy out with the same probability for large $L$. Neither alternative presumes that Lehmer fails.

## Two independent tests of one candidate

Let $E_b(P)$ be minus the log probability that a random width-$`b`$ difference is a multiple of $P$. The power-order discriminant estimate, valid for $b\ge d$, is

```math
    E_b(P)\le bH+\frac d2\log(b/R)+C_1d.                                    \tag{1}
```

Indeed, in the integral power basis add independent uniform noise on the centered unit cube to the endpoint of an ordinary word. Its differential entropy is the discrete Shannon entropy of the endpoint, which bounds the collision cost above. If the $b$ columns of its coefficient vectors form a matrix $V$, then the smoothed covariance is at most $VV^{\mathsf T}/3$, since the first $d$ columns are the identity. In conjugate coordinates Hadamard bounds $|\mathrm{disc}(P)|\det(VV^{\mathsf T})$ by $b^d e^{2(b-1)H}$. Gaussian maximal entropy gives (1). [Full discriminant estimate](../../solved-conjectures/research/lehmer-mahler-measure/how-soon-even-and-odd-binary-powers-have-a-crossing-collision.md#comparing-the-full-word-with-its-two-lanes)

For any monic unit-constant polynomial $G$ of degree $r\le b$, one has simultaneously

```math
 E_b(G)\ge bI(\log M(G)),\qquad
 E_b(G)\ge \frac r2\log(1+\lfloor b/r\rfloor).                                \tag{2}
```

The first inequality is the binary remainder estimate. For the second, discard the last incomplete block and use the collision Fourier integral on the character torus of the free additive group $\mathbb Z[T]/G$. Columns in each full block of $r$ sites form a unimodular basis, since multiplication by $T$ is invertible. Hölder over the $t=\lfloor b/r\rfloor$ blocks bounds collision probability by $[4^{-t}\binom{2t}{t}]^r$. This is at most $(t+1)^{-r/2}$ by induction in $t$. The argument covers repeated factors. [Binary remainder estimate](../../solved-conjectures/research/lehmer-mahler-measure/the-sharp-lehmer-bound-and-signed-polynomial-gcds.md#a-bound-on-the-largest-binary-word-fiber)

Put $g=\lceil K\log^4(2n)\rceil$, $a=\lfloor n/3\rfloor$ and $b=n-a-g$, with the absolute gluing constant $K$ from the two-word construction. Thus $a\sim d/H$, $b\sim2d/H$, and $g=o(d)$. Indeed Dobrowolski gives $H\gg (\log(3d))^{-3}$, so $n$ is at most polynomial in $d$, while $d\to\infty$ as $H\to0$. Fix a nonzero signed $A$ of width $a$ with $P\mid A$. An excess irreducible $Q$ of $A/P$ survives the independent width-$`b`$ block conditioned on its being a $P$-collision with probability $\exp[E_b(P)-E_b(PQ)]$. Write $e=\deg Q$ and $J=\log M(Q)>0$. If this probability exceeds $e^{-d}$, (1) and $R\ge c_0d$ give

```math
             E_b(PQ)\le \tfrac d2 L+O_{c_0}(d).                              \tag{3}
```

By the height part of (2), $I(H+J)=O_{c_0}(HL)$. Since $I$ is increasing and $I(s)/s\to1$ at zero, it follows that $J=O_{c_0}(HL)$. For the rank part set $r=d+e\le\deg A<a$. The second inequality in (2) first gives $r=O_{c_0}(dL)$ since $b>r$. It follows that $\log(b/r)\ge L-\log L-O_{c_0}(1)$. Using $\log(1+\lfloor b/r\rfloor)\ge\log(b/r)$ in (2) and (3) now gives $r\le2d$ for large $L$. Inserting this back gives $\log(b/r)\ge L-O(1)$ and hence $e\le C(c_0)d/L$. There are at most $a$ excess candidates of $A/P$. The stated conditional error follows by summing the individual bounds.

If such a candidate exists, write $Q(T)=Q_0(T^k)$ with the exponent gcd $k$ as large as possible. Then $Q_0$ is irreducible, a nontorsion unit polynomial and has the same Mahler measure. For small $H$, Smyth's bound gives reciprocity. This proves the second alternative. If no such candidate exists anywhere, the two independent blocks, conditioned on both colliding at $P$, have stripped gcd $P$ with probability tending to one. Indeed the first block is zero with probability at most $2^{-a}e^{E_a(P)}=o(1)$, and the estimate above handles every nonzero first block. The second block has span greater than $a$ with conditional probability tending to one since $(b+1)2^{-b+a+1}e^{E_b(P)}=o(1)$.

For the remaining conditioned blocks at least half of the shifts $j=a,\ldots,a+g$ make $J(A+T^jB)=P$. This uses the nonzero Laurent polynomial $`AA^\#-BB^\#`$, where $B$ is the second block and $`B^\#(T)=B(T^{-1})`$. Only $O(\log^4(2n))$ shifts can leave an unwanted nontorsion factor. Each shift prescribes exactly $g$ zero digits in the actual width-$`n`$ difference, with probability $2^{-g}$. Hence the isolation probability is at least $2^{-g-1}(1-o(1))\exp[-E_a(P)-E_b(P)]$. Applying (1) at both lengths gives $E_a(P)+E_b(P)\le dL+O_{c_0}(d)$ and the first alternative. [Gluing and the exceptional shifts](what-a-binary-difference-and-its-reversal-isolate.md#varying-the-distance-between-two-blocks)

## Detection of primitive degree records without a discriminant assumption

If Lehmer fails, there are degree records $P$ with $H\to0$ for which all nontorsion unit irreducibles up to $d\log^4(2d)$ have logarithmic measure at least $(1-o(1))H$. Choose a polynomial of the **least degree** at each record value. Its exponent gcd equals one. If $P(T)=Q(T^k)$ with $k>1$, then $Q$ would have the same measure at smaller degree. Its roots already have minimal degree among their root-of-unity twists. Indeed absolute logarithmic height is unchanged under twisting, so a lower-degree twist would have smaller Mahler measure inside the record degree bound. The record selection follows by taking the minimum through degree $b_j$, where $b_{j+1}=\lceil b_j\log^4(2b_j)\rceil$, and passing to a subsequence on which the ratio of the two consecutive minima tends to one. [Degree record selection](which-factor-two-ordinary-binary-collisions-recover.md#choosing-record-degrees-where-all-competing-factors-are-too-large)

Put $D=1+\max(0,\log(d/R))+\log(1/H)$. For a sufficiently large absolute $A$, every integer width in the interval

```math
             A dD/H\ \le n\le d\log^4(2d)                                    \tag{4}
```

satisfies $\Pr(J(F)=P)\ge\exp[-C nH]$ at these primitive records for an absolute $C$. To verify this, the block lengths $a,b$ are again asymptotically one and two thirds of $n$. For $l=a,b$, (1) gives $E_l(P)\le lH+\frac d2\log(l/R)+C_1d$. Writing $B=lH/d$ expresses the last two terms as at most $d[\frac12(\log B+D)+C_1]$. By choosing $A$ large we ensure this is at most $lH/4$ throughout (4), including at its lower end. Every excess $Q$ of a first block has $I(H+\log M(Q))\ge(2-o(1))H$ by the record property. Thus its conditional chance in the second block is at most $\exp[-(3/4-o(1))bH]$. Union over the candidates and the same two-block shift averaging prove the bound, since $g=o(nH)$ and the two width-$`a,b`$ zero/span exceptions are exponentially small.

In particular there is an absolute $A_1$ such that the prescribed width

```math
        n(d)=\left\lceil A_1 d\frac{\log^4(3d)}{(\log\log(9d))^3}\right\rceil
```

suffices to test **only** exponent-primitive reciprocal irreducibles of degree exactly $d$. Indeed $R\ge1$ and Dobrowolski's bound gives $1/H\ll (\log(3d)/\log\log(9d))^3$, so (4) applies for large records. A uniform positive rate for this restricted event would imply Lehmer. Conversely a Mahler gap gives an exponential upper bound even allowing all degrees and power substitutions by the reflected-pair argument. The gap remains open. [Reflected-pair upper bound](what-a-binary-difference-and-its-reversal-isolate.md#the-uniform-upper-bound-under-a-mahler-gap)

## Reading the test in a prime cycle

At a prime $p$ with a reducing root $x$ of $P$ and $\log p>d\log n+(n-1)H$, all ordinary binary equalities through width $n$ at $x$ are precisely those at a complex root of $P$. Indeed a nonzero native signed evaluation has nonzero integer norm of magnitude at most $n^d e^{(n-1)H}$, and a prime at which it vanishes must divide its norm. Thus the two conditional block laws and the common-factor exclusions above can be measured using equality of the actual sums in $\mathbb F_p$. This includes the natural width $n=\lfloor\log_2p\rfloor$ whenever the displayed inequality holds. The smaller-degree alternative describes an integral factor of a sampled word. The claim about the prime mark concerns the original factor $P$.

## Keeping the complete cyclotomic part in the observed gcd

Under the first section's assumptions $R\ge c_0d$, $L=\log(1/H)$ and $n=\lceil3d/H\rceil$, write $G$ for the **full** monic gcd of $`F,F^*`$ over the rationals. For a constant $C=C(c_0)$ one has

```math
  \Pr\!\left(F\ne0,\ P\mid G,\ \deg(G/P)\le Cd/L,
           \ \log M(G/P)\le C H L,\ T\nmid G\right)
                      \ge \exp[-dL-Cd].                                    \tag{5}
```

This bounds the total degree of every unwanted factor, including all roots of unity with their full multiplicities. In particular $P$ is the unique largest-degree irreducible in the entire gcd when $H$ is small. It occurs simply and occupies a fraction $1-O_{c_0}(1/L)$ of its degree. This applies to an individual $P$ with good root discriminant, without an assumption on neighboring degree records. The rational gcd of the actual two-word sample identifies the input on the event in (5).

For the number of possible divisors, any nonzero integral polynomial of degree $O(n)$ has at most $O(\sqrt n)$ distinct cyclotomic factors. Indeed $`\#\{q:\varphi(q)\le y\}\ll y`$. To prove this, the mean of $(q/\varphi(q))^2$ over $q\le X$ is bounded by the convergent product $\prod_\ell(1+a_\ell/\ell)$ over primes, where $a_\ell=(1-1/\ell)^{-2}-1=O(1/\ell)$. Expand the product over the primes dividing $q$ and use the count of multiples of each squarefree divisor. For $2^j y<q\le2^{j+1}y$, $\varphi(q)\le y$ requires $(q/\varphi(q))^2>2^{2j}$. Summing the resulting $O(2^{-j}y)$ bounds and adding $q\le y$ proves the claim. Thus $t$ distinct cyclotomics have total degree at least $c t^2$, as follows by ordering the totients with repetitions.

A nonzero signed block of width $n$ consequently has at most $\exp[O(\sqrt n\log(2n)+\log^4(2n))]=\exp[o(d)]$ monic divisors after removing powers of $T$. This uses the bound $O(\log^4(2n))$ on its noncyclotomic factors counted with multiplicity. Every one of the at most $O(\sqrt n)$ distinct cyclotomic factors allows at most $n+1$ different multiplicities. Perform the two tests (2) for **every** such divisor $W$ of $A/P$, replacing $e$ by $\deg W$ and $J$ by $\log M(W)$. The proofs of (2) and (3) apply to products including cyclotomic and repeated factors. A union bound at threshold $e^{-d}$ shows that conditional on $P\mid B$, with probability at least $1-\exp[-(1-o(1))d]$ the entire excess in $\gcd(A,B)$, apart from $T$, has degree at most $Cd/L$ and log measure at most $CHL$. Here one takes $W$ to be the excess divisor itself on any failing outcome.

To control the new cyclotomic factors introduced by a shift, consider any nonzero $A,B$ of unequal spans, each fitting in width $n$, and $`C_0=AA^\#-BB^\#`$. Choose $j$ uniformly from $g+1$ consecutive shifts placing the supports disjointly, and put $F_j=A+T^jB$. For $\Phi_q$ write $v_q$ for its polynomial valuation on Laurent polynomials, $t_q=\min(v_q(A),v_q(B))$ and $s_q=v_q(F_j)$. Since $\Phi_q$ is reciprocal, its valuation in $`\gcd(F_j,F_j^*)`$ is $s_q$. Then

```math
       \mathbb E_j\sum_q\varphi(q)(s_q-t_q)
                         \le C_2(\sqrt n+n/(g+1)).                            \tag{6}
```

Indeed $s_q\ge t_q$, and $s_q\le v_q(C_0)$ by the identity $`C_0=F_jF_j^\#-T^{-j}F_jB^\#-T^jBF_j^\#`$. Clear a power of $T$ in $C_0$ to obtain a nonzero integral polynomial of degree at most $2n$. In particular $\sum_q\varphi(q)v_q(C_0)\le2n$.

Divide $A,B$ by $\Phi_q^{t_q}$ to obtain $A_0,B_0$, and choose a primitive $`q`$th root $z$. At least one of $A_0(z),B_0(z)$ is nonzero. When only one is nonzero there is no excess. Otherwise $s_q>t_q$ forces $z^j=-A_0(z)/B_0(z)$ and thus picks at most one residue class modulo $q$. Within that class the derivative at $z$ of $A_0+T^jB_0$ is

```math
             A_0'(z)+z^j B_0'(z)+jz^{j-1}B_0(z).
```

It is affine in the integer $j$ with a nonzero slope. Thus at most one shift gives excess multiplicity greater than one. The expected simple excess for this order is at most $1/q+1/(g+1)$, and the additional multiplicity contributes at most $v_q(C_0)/(g+1)$. After multiplication by $\varphi(q)$ the first terms sum to at most the number of distinct cyclotomic factors of $C_0$ since $\varphi(q)\le q$. The remaining terms sum to at most $4n/(g+1)$. This proves (6), even when $q=1$. For example $A=1-T-T^2+T^6+T^7$ and $B=-1$ have $s_1=1$ at every integer $j\ge8$ except $j=10$, where $s_1=2$. Here $F_j'(1)=10-j$ and $F_{10}''(1)=-20$.

Now take $g=\lceil\sqrt n\rceil$ in the original construction. The block estimates still hold because $g=o(d/L)$. For a fixed good pair with unequal spans, at most $O(\log^4(2n))$ shifts let any nontorsion factor of $`\gcd(F_j,F_j^*)`$ occur with greater multiplicity than in $\gcd(A,B)$. For such an excess the factor divides $C_0$ and dividing out its common multiplicity gives at most one bad shift at a root of infinite order, as in the two-word proof. By (6) and Markov's inequality at least three quarters of the shifts add at most $O(\sqrt n)$ total cyclotomic degree. Thus a fixed positive fraction of shifts gives both required bounds, including every cyclotomic factor.

To enforce $T\nmid G$, translate a nonzero first block to have a nonzero constant coefficient before gluing. Its span, divisibility by $P$, and all valuations away from $T$ are preserved. Each first block after translation has at most $a$ preimages of width $a$. They are shifts with the same multiset of signed digits and have equal product probabilities. Hence the law of the translated first block is bounded above by $a$ times the ordinary width-$`a`$ law restricted to nonzero blocks. The same bound holds for the subprobability measure restricting to collisions because translation preserves collisions. This costs at most a factor $a$ in the lower probability bound. A uniform shift always prescribes precisely $g$ further zero coefficients. Combining these facts with $g+\log a=o(d)$ and (1) proves (5).

At the degree records in (4), a weaker relative-to-width conclusion about the full gcd holds without the hypothesis on $R$. With probability at least $\exp(-C nH)$ the observed gcd is $P$ times a product of cyclotomic polynomials of total degree at most $CnH/\log(1/H)$, and has a nonzero constant coefficient. To see this, $E_b(P)\le(5/4)bH$ in that range. If a divisor of the first block of degree $r$ survives a fresh conditioned block with probability at least $\exp(-bH/4)$, the rank part of (2) first gives $r\ll bH$ using $r\le a<b$. Inserting this estimate into $r\log(b/r)\ll bH$ gives $r\ll bH/\log(1/H)$. The first block has $\exp[O(\sqrt n\log n+\log^4(2n))]=\exp[o(bH)]$ possible divisors. Here $n$ is at most $d\log^4(2d)$, $bH\gg d$ and $\sqrt n\log n=o(d)$. Thus the entire common divisor has this degree bound with conditional probability tending to one. The height test at degree records separately eliminates all excess nontorsion factors. Apply (6) with $g=\lceil\sqrt n\rceil$ and translate the nonzero first block as in (5). The inequalities $g=o(nH/\log(1/H))$ and $g+\log a=o(nH)$ absorb all further costs.

## What one collision distinguishes at every short stride

Take a sequence of reciprocal least-degree Mahler records as above with $H\to0$ and width $m$ satisfying $d\log(2m)=o(mH)$. The original width $m=\lceil d(\log(2d))^4\rceil$ qualifies. For an ordinary difference $D=U-V$ conditioned on vanishing at a root $\alpha$ of $P$, and for each integer $q\ge2$, write

```math
                       X_r=\sum_{i\equiv r\bmod q} [T^i]D\,\alpha^i,
                        \qquad 0\le r\lt q .
```

With conditional probability at least $1-e^{-mH/2}$ for sufficiently large members of the sequence, the following holds simultaneously for **every integer** $2\le q\le 1/(8H)$. If integers $c_r$ satisfy $|c_r|\le\exp(mH^2)$ and $\sum_r c_r X_r=0$, then all the $c_r$ are equal. All constant choices work because the whole difference vanishes.

In particular, take a single observed pair $U,V$ from this event and at each residue class independently choose the bits of $U$ or those of $V$. The resulting $2^q$ genuine ordinary masks give exactly $2^q-1$ distinct endpoints. The only repeated endpoint is the one shared by the original two masks. This holds at all these strides for the same observed pair.

For the proof put $K=\mathbb Q(\alpha^q)$ and $e=[\mathbb Q(\alpha):K]$. The relative norm of $\alpha$ to $K$ is $\zeta\alpha^e$ for a root of unity $\zeta$, as all relative conjugates have the same $`q`$th power. Its absolute logarithmic height is $eH/d$, and its degree is at most $d/e$, so its log Mahler measure is at most $H$. It is nontorsion. Minimal degree of the record forces $e=1$. Thus *every* positive power retains the field and $\log M(\alpha^q)=qH$. [Relative norm and the stable field of a multiplicative line](../../solved-conjectures/research/lehmer-mahler-measure/counting-multiplicatively-unrelated-exceptions-in-a-prime-cycle.md#the-smallest-measure-and-degree-on-one-line)

Before conditioning, the $X_r$ are independent, each with largest atom at most $\exp[-\lfloor m/q\rfloor I(qH)]$. Indeed the largest mass of a difference of independent copies of any binary endpoint is bounded by the largest binary atom. For fixed nonconstant $c$, expose all but two lane values whose coefficients are distinct. The two equations with weights $1$ and $c_r$ uniquely specify both remaining values, giving joint probability at most $\exp[-2\lfloor m/q\rfloor I(qH)]$. The conditioning costs at most $\exp[(1+o(1))mH]$. From the positive series for $I$ one has $I(s)\ge(1-e^{-2s})/2\ge s-s^2$, so $I(qH)\ge(7/8)qH$ in the prescribed range. The log of the number of joint choices of $q$ and $c$ is at most $(1/8+o(1))mH$, using $mH^2\to\infty$. The union bound gives the asserted conditional probability. Any coincidence between two reassembled ordinary masks provides such a vector with entries in $`\{-1,0,1\}`$. A nonzero constant vector here is possible only between the all-$`U`$ and all-$`V`$ masks. At primes preserving the original binary partition, the same count of ordinary endpoints transfers directly.

## All torsion twists, powers and radicals on the same line

At the same records and widths, with conditional probability at least $1-\exp[-(1-o(1))mH]$, the only roots of $D$ multiplicatively dependent modulo torsion on a conjugate of $\alpha$ are the roots of $P$, each simple. This addresses every torsion order and arbitrary rational powers simultaneously. It allows other roots on independent multiplicative lines.

First $\alpha$ is primitive in the units of $K=\mathbb Q(\alpha)$ modulo roots of unity. Otherwise $\alpha=\zeta u^k$ there for some $k>1$, and $u$ would have smaller log measure in degree at most $d$. For any $\beta$ with $\beta^a=\zeta\alpha^b$, take $a>0$ and $b\ne0$. Such a $\beta$ is an algebraic unit. A power killing $\zeta$ and the field stability above show $K\subseteq\mathbb Q(\beta)$. Put $e=[\mathbb Q(\beta):K]$. The norm identity modulo torsion yields $a[N_{\mathbb Q(\beta)/K}\beta]=be[\alpha]$ in the free abelian group of units of $K$ modulo torsion. Primitivity gives $\ell=be/a\in\mathbb Z$, so $\beta^e=\eta\alpha^\ell$ for a root of unity $\eta\in\mathbb Q(\beta)$ and $\log M(\beta)=|\ell|H\ge H$. [Integral multiples of the log measure along a line](../../solved-conjectures/research/lehmer-mahler-measure/the-sharp-lehmer-bound-and-signed-polynomial-gcds.md#simultaneous-power-substitutions-and-units-on-the-same-rational-line)

If $\beta$ is a root of a nonzero signed word of width $m$, then $e\le m/d$ and $|\ell|\le\log(m)/(2H)$ since Parseval and Jensen give $M(D)\le\sqrt m$. Also $[\mathbb Q(\eta):\mathbb Q]\le m$, so its order is at most $2m^2$ by $\varphi(t)\ge\sqrt{t/2}$. Enumerating $e$, $\ell$ and these finitely many roots of unity, the equations $Z^e=\eta\alpha^\ell$ give only polynomially many candidate roots in $m$, since $1/H\ll\log^3(3m)$. A Galois automorphism brings any candidate over the line of another conjugate to this one without changing its minimal polynomial.

For each candidate with minimal polynomial $Q\ne P$ we require $PQ\mid D$. When $Q=P$, testing a repeated root requires $P^2\mid D$. The logarithmic measure of either product is at least $2H$. The binary remainder bound at that product gives conditional probability at most $\exp[(1+o(1))mH-mI(2H)]=\exp[-(1-o(1))mH]$. The event $D=0$ has conditional probability at most $2^{-m}\exp[(1+o(1))mH]$. The polynomial count costs $O(\log m)=o(mH)$ in the exponent, proving the claim.
