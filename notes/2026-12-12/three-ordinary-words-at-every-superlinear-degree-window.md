# Three ordinary words at every superlinear degree window

Choose three independent fair binary polynomials of width $m$, denoted by $U_0,U_1,U_2$. Write $D_i=U_i-U_0$ for $i=1,2$. For two nonzero polynomials let their stripped gcd be their monic rational gcd after deleting every power of $T$ and every cyclotomic factor with its full multiplicity. Let $r_{m,D}$ be the probability that both differences are nonzero and that this stripped gcd is a single simple reciprocal irreducible of degree exactly $D$.

For **every** integer schedule $m=m(D)$ such that $m/D\to\infty$ through even degrees, the optimal lower exponential rate satisfies
```math
 \liminf_{D\to\infty,\ 2\mid D}\frac{-\log r_{m(D),D}}{m(D)}
       = \inf_\alpha \lambda_3(\alpha).
```
The infimum ranges over all nontorsion algebraic units, and $\lambda_3(\alpha)$ is the exponential decay rate for three independent words to have equal values at that one fixed $\alpha$. Set $-\log 0=+\infty$. In particular a uniform positive exponent for any one such schedule is equivalent to Lehmer's conjecture. The growth of the ratio can be arbitrarily slow. If $m\le BD$ for a fixed $B$, there is always a positive bound on the rate, independently of Lehmer. The construction for superlinear widths uses irreducibles $P(T^k)$ of inflated degree. A restriction to polynomials that do not come from this substitution would require a different argument. [Earlier criterion at a specific width](which-factor-two-ordinary-binary-collisions-recover.md)

## The rate at one unit

For the endpoint distribution $\mu_n$ of a length-$`n`$ word at $\alpha$, put $\rho_n(\alpha)=\sum_y\mu_n(y)^3$. Agreement separately on two consecutive blocks implies agreement on their concatenation, so $\rho_{a+b}\ge\rho_a\rho_b$. Consequently
```math
 \lambda_3(\alpha)=\lim_n -n^{-1}\log\rho_n(\alpha)
               =\inf_{n\ge1}-n^{-1}\log\rho_n(\alpha).
```
Write $H=\log M(\alpha)$ and $d=[\mathbb Q(\alpha):\mathbb Q]$. The endpoint support has size at most $(2n+1)^d e^{(n-1)H}$ by packing algebraic integers at the embeddings. The probability of a triple coincidence on a support of size $K$ is at least $K^{-2}$. In the other direction the largest atom of the binary remainder modulo a monic unit-constant polynomial $F$ is at most $e^{-n I(\log M(F))}$, also for products and repeated factors. Here $`I(s)=v\mathop{\mathrm{arctanh}}(v)-s`$, $v=\sqrt{1-e^{-2s}}$, is increasing. Squaring the largest atom bounds $\rho_n$ from above. Thus
```math
             2 I(H)\le\lambda_3(\alpha)\le 2H .
```
In particular the infimum in the theorem is positive exactly when the Mahler gap is positive. Algebraic integers of nonunit norm have Mahler measure at least two. [Support estimate](which-factor-two-ordinary-binary-collisions-recover.md#counting-the-factors-that-a-second-collision-can-keep) · [Largest binary remainder bound](../../solved-conjectures/research/lehmer-mahler-measure/the-sharp-lehmer-bound-and-signed-polynomial-gcds.md#a-bound-on-the-largest-binary-word-fiber)

## Finding two signed relations at the infimum

Call a reciprocal irreducible $P$ admissible here if two nonzero signed polynomials $W_1,W_2$ with coefficients in $`\{0,1,-1\}`$ have stripped gcd exactly $P$. The two witnesses may agree. The infimum of $\lambda_3$ is unchanged by restricting to admissible polynomials.

Indeed Lehmer's degree-ten Salem unit has measure below $1.18$, so the unrestricted infimum is at most $2\log(1.18)$. The series $I(s)=\sum_{j\ge1} v^{2j}/(2j(2j-1))$ gives $I(\log(5/4))\ge 9/50>\log(1.18)$. We may therefore approach the infimum with units of measure below $5/4$. These are reciprocal by Smyth's theorem. For $0<s\le\log(5/4)$ the same series gives $I(2s)\ge(1-e^{-4s})/2>s$, by concavity and the endpoint inequality. [Lehmer's Salem number](https://www.maths.ed.ac.uk/~chris/papers/Salem_survey290115.pdf#page=5) · [Smyth's nonreciprocal lower bound](https://doi.org/10.1112/blms/3.2.169)

Fix such a $P$. The support bound at its root is eventually smaller than $2^n$, so some nonzero signed relation $W$ is divisible by $P$. Among all noncyclotomic irreducibles dividing **every** signed relation for $P$, take a $Q$ of least log measure $s$. The list is finite since each divides $W$, and it includes $P$. Every binary equality at $P$ is an equality at $Q$, whence $\lambda_3(Q)\le\lambda_3(P)$. Also $s\le\log M(P)$, so $Q$ is reciprocal.

Suppose every signed relation at $Q$ were divisible by $QR$, where $R$ is a noncyclotomic irreducible (possibly $Q$). The binary partitions modulo $Q$ and $QR$ would coincide at every width. Combining the support bound at $Q$ and the largest atom bound at $QR$ would give $I(s+\log M(R))\le s$ after taking $n\to\infty$. Since $I(2s)>s$, this forces $\log M(R)<s$. But $R$ would divide every signed relation at $P$, contradicting the choice of $Q$. Thus for each other noncyclotomic factor of $W$ there is a signed $Q$-relation omitting that factor, and if $Q^2\mid W$ there is a signed $Q$-relation containing $Q$ simply.

These finitely many relations can be joined in a single second witness. If there are no exclusions, take $W$ itself. Otherwise choose one relation for each exclusion and add widely separated monomial shifts of them. For each shift choose independently among $N$ consecutive exponents within its own interval, with the intervals spaced far enough that the shifted polynomials have disjoint supports. For a proposed extra factor, expose all shifts except the one assigned to it. At a root of that factor, vanishing prescribes at most one remaining shift because the root is nontorsion and the assigned coefficient is nonzero. For the exclusion of $Q^2$ apply the same test after division by $Q$. With $N$ larger than the number of exclusions, some choice succeeds for all. The resulting signed polynomial and $W$ have stripped gcd $Q$, as asserted.

## Isolating a fixed factor after degree inflation

Fix an admissible $P$ and two signed witnesses. For every sufficiently large prime $k$, the polynomial $P_k(T)=P(T^k)$ is irreducible. Indeed a nontorsion unit $\alpha$ is an exact $`k`$th power in $K=\mathbb Q(\alpha)$ for only finitely many primes $k$. Any such root is an algebraic integer of bounded degree and bounded house and thus belongs to a finite set, and no nontorsion element has two distinct positive powers equal to $\alpha$. For $v^k=\alpha$, if $e=[K(v):K]<k$, then $N_{K(v)/K}(v)^k=\alpha^e$. Bézout's identity would make $\alpha$ a $`k`$th power in $K$. It follows that $[\mathbb Q(v):\mathbb Q]=k\deg P$, as required. The substitution preserves reciprocity and Mahler measure.

Let $E_m(P_k)$ be the event defining $r_{m,k\deg P}$ with the factor prescribed to be $P_k$. For constants depending only on the two fixed witnesses, whenever $m\ge C_P(k+\log^2(2+\log(2m)))$,
```math
  e^{-C_P\log^2(2+\log(2m))}\,\rho_m(v)
       \le \Pr(E_m(P_k))\le\rho_m(v).
```
Here and below one can increase $C_P$ to cover bounded widths. The following planting argument gives the lower bound using only ordinary independent binary input.

For any nontorsion algebraic unit $z$ and $h$ independent fair bits, the largest atom of $\sum_{u<h}\epsilon_u z^u$ is at most $e^{-c\sqrt h}$ with absolute $c>0$. If $\deg z\ge\sqrt h$, freeze all but the first $\lfloor\sqrt h\rfloor$ bits and use linear independence. Otherwise Dimitrov gives a conjugate of modulus at least $2^{1/(4\deg z)}$. Retain the bits whose indices are multiples of $4\deg z$ and expose the others. The retained choices give distinct values at this conjugate since the leading differing term dominates the finite sum of every preceding retained modulus. The same argument applies to any positive power of $z$. [Dimitrov's house theorem](https://arxiv.org/abs/1912.12545)

Any nonzero signed difference of width $m$ has at most $C\log^4(2m)$ noncyclotomic irreducible factors counted with multiplicity. Its log measure is at most $\tfrac12\log m$ by Jensen and Parseval, and every such factor has degree at most $m$ and log measure at least $c/(\log(2m))^3$ by Dobrowolski. Initial monomials and signs do not affect the estimate. Take $h=\lceil A\log^2(2+\log(2m))\rceil$ with $A$ an absolute constant large enough that this count times $e^{-c\sqrt h}$ is less than one half. [Dobrowolski's lower bound](https://doi.org/10.4064/aa-34-4-391-401)

For each $W_s$ choose the fixed stride $b_s=1+\deg W_s$. In a separate interval place the $h$ translates
```math
               T^{a_s+b_su}W_s(T^k),\qquad 0\le u\lt h .
```
Their supports are disjoint for primes $k>b_s$. Equality of positions would give $b_s(u-u')=k(j'-j)$, hence $b_s\mid j'-j$, while $|j'-j|<b_s$. The interval needed has length $O_P(k+h)$. Take also a disjoint translate of $W_1(T^k)$, and on its support prescribe binary triples realizing this same difference for both $D_1,D_2$. This forces both polynomials to be nonzero.

On each of the other translates, let $U_0=U_1$ be the negative part of the signed translate and let $U_2$ choose either the negative part or the positive part. Conditional on these prescriptions the choices $\epsilon_u$ are independent fair bits. The contribution to $D_1$ is zero, and the contribution to $D_2$ from the interval for $s$ is
```math
         T^{a_s} W_s(T^k)\sum_{u\lt h}\epsilon_u T^{b_su}.
```
Only points of the actual supports have been prescribed. There are $O_P(h)$ such points, regardless of $k$. The probability of compliance is therefore at least $2^{-O_P(h)}$. At all other sites require the three free subwords to agree at $v$. Their probability of agreeing is at least $\rho_m(v)$, because adding the complementary independent sites convolves the endpoint law with a probability measure and contracts its $\ell^3$ norm. These two events are independent.

Expose the free sites after this conditioning. Both full differences are divisible by $P_k$, and $D_1$ is now fixed independently of the remaining fair choices. For any other noncyclotomic irreducible $Q\mid D_1$, at least one $W_s(T^k)$ is nonzero at a root $\gamma$ of $Q$. This follows by substituting in a Bézout identity for the two witnesses, since powers of $T$ and cyclotomics acquire only zero or torsion roots under substitution. Expose all choices except those for this $s$. Vanishing of $D_2(\gamma)$ prescribes one value of a binary word at the nontorsion unit $\gamma^{b_s}$. For $P_k^2\mid D_1$ apply the same argument to $D_2/P_k$ at $v$, using a witness for which $W_s(T^k)/P_k$ is nonzero there. Such a witness exists because the common multiplicity of $P$ was one and $P_k$ is separable. The preceding factor count and the largest atom estimate show that with conditional probability at least one half every exclusion succeeds. This proves the comparison.

## Recovering the optimal exponent

For $m=ak+b$, $0\le b<k$, linear independence of $1,v,\ldots,v^{k-1}$ over $K$ separates the binary sites by their residues modulo $k$. Exactly $b$ classes have length $a+1$ and the rest have length $a$, giving
```math
              \rho_m(v)=\rho_a(\alpha)^{k-b}\rho_{a+1}(\alpha)^b .
```
Whenever $m/k\to\infty$, its negative logarithm divided by $m$ tends to $\lambda_3(\alpha)$. The preceding comparison gives the same limit for the event that the stripped gcd equals exactly $P_k$. Applying this along $D=k\deg P$ to each fixed admissible $P$ proves that the liminf in the theorem is at most the asserted infimum.

For the reverse inequality denote the unrestricted infimum by $`\lambda_*`$. For polynomials of measure at most three, the number of candidates of degree $D$ is at most $\exp(O(D))$ by Dubickas and Konyagin. Each prescribed triple coincidence has probability at most $`e^{-m\lambda_*}`$ by subadditivity. For candidates of measure greater than three expose $U_0,U_1$. Their nonzero difference has fewer than $m$ distinct factors, and the probability that $D_2$ also contains any given one of these candidates is at most $e^{-m I(\log 3)}$. Since $`I(\log 3)\ge4/9>2\log(1.18)\ge\lambda_*`$, the resulting two bounds give the reverse inequality for $m/D\to\infty$. This uses only the published exponential-in-degree polynomial count. [Dubickas and Konyagin](https://doi.org/10.4064/aa-86-4-325-342) · [Explicit restatement of the count, equation (3)](https://nyjm.albany.edu/j/2024/30-37p.pdf#page=2)

If $m/D$ stays bounded, reveal $U_0,U_1$ as above. For a proposed degree-$`D`$ factor, the first $D$ bits of $U_2$ are uniquely determined if a solution exists after all other bits have been exposed. Consequently $r_{m,D}\le(m/D)2^{-D}$ when $m\ge D$, and the event is empty when $m<D$. Each fixed aspect ratio therefore gives an exponential bound without assuming a Mahler gap.

## The same exponent from subset sums in prime cyclic groups

There is a direct way to read the right side of the theorem entirely from ordinary prime-cycle counts. At width $n\ge2$, for prime $p$ and $y\in\mathbb F_p^\times$, let $N_{n,p,y}(t)$ count the subsets $`J\subseteq\{0,\ldots,n-1\}`$ with $\sum_{j\in J}y^j=t$ in $C_p$. Then
```math
 A_n=\max_{\substack{p>n^{3n/2}\\ \mathop{\mathrm{ord}}_p(y)>2n^2}}
       8^{-n}\sum_{t\in C_p}N_{n,p,y}(t)^3
       = \sup_{\alpha}\rho_n(\alpha),
 \qquad
 \lim_{n\to\infty}\frac{-\log A_n}{n}=\lambda_* .
```
The size threshold on $p$ makes exact transfer elementary. If a signed word $W\ne0$ vanishes at $y$, remove its initial monomial and normalize its sign. Some monic irreducible factor $Q$ vanishes at $y$ modulo $p$, so there is a map $\mathbb Z[\alpha]\to\mathbb F_p$, $\alpha\mapsto y$, for a root $\alpha$ of $Q$. This is a unit. If it were torsion of order $j$, then $\varphi(j)<n$ would give $j\le 2n^2$ by $\varphi(j)\ge\sqrt{j/2}$, contradicting the order of $y$. For any other signed difference $V$ of width $n$ with $V(\alpha)\ne0$,
```math
 0<|N_{\mathbb Q(\alpha)/\mathbb Q}(V(\alpha))|
    \le n^{\deg Q}M(Q)^{n-1} \le n^{3n/2}\lt p
```
because $M(Q)\le M(W)\le\sqrt n$. Hence reduction preserves every labeled equality between the $2^n$ binary words. If there is no collision at $y$, the triple probability is $4^{-n}$, the smallest possible on $2^n$ words.

Conversely, fix any nontorsion algebraic unit $\alpha$. There are arbitrarily large primes where its monic minimal polynomial has a root in $\mathbb F_p$, by Schur's theorem on prime divisors of polynomial values. Exclude the prime divisors of the finitely many nonzero norms of signed differences at this width and of $\alpha^j-1$ for $1\le j\le2n^2$. At each remaining prime with a root, the labeled partition transfers exactly and the order exceeds $2n^2$. This proves equality at finite width, and the maximum exists since a width admits only finitely many labeled partitions. Taking limits uses $`-n^{-1}\log\rho_n(\alpha)\ge\lambda_*`$ for every $\alpha$ and testing a fixed unit on the other side before taking its infimum. This formulation maximizes over primes at each width. It makes no claim about a typical prime of size exponential in the width. [Earlier transfer for a minimizing support](one-ordinary-multiplier-per-width-with-half-the-bits-in-each-block.md) · [Published finite-field formulation with density quantifiers](https://arxiv.org/abs/1810.13363)

For example take $n=11$, $y=101$ and $p=L(101)=111555789528134259499$, where $L$ is the degree-ten polynomial below. This prime exceeds the stated threshold and $y$ has multiplicative order $(p-1)/6$. A primality certificate is the base 2 in Lucas's criterion with the complete factorization $p-1=2\cdot3\cdot17\cdot83\cdot101\cdot12689\cdot10281703577$. Direct addition of the eleven successive powers in $C_p$ gives 2,040 residues represented once and four represented twice, for an ordered triple count of $2040+4\cdot2^3=2072$. Natively the only nonzero signed relations of width 11 are $L$ and $-L$, which give exactly the same histogram. This is an example for a specified multiplier.

For a second interpretation fix a positive integer $B$ and write $`\kappa_B=\liminf_{D\to\infty,\,2\mid D}-(BD)^{-1}\log r_{BD,D}`$. Then $\kappa_B\ge(\log 2)/B$ and $`\lim_{B\to\infty}\kappa_B=\lambda_*`$. Indeed the bounded-measure count gives $`\kappa_B\ge\min(\lambda_*-C/B,I(\log3))`$. For every fixed admissible $P$ of degree $d$ and sufficiently large fixed $B$ in terms of the witnesses, use $D=kd$ along primes. The planted sites then fit, their probability cost has logarithm $o(k)$, and every residue class has length exactly $Bd$. This gives $\kappa_B\le -(Bd)^{-1}\log\rho_{Bd}(\alpha)$. First let $B\to\infty$, then take the infimum over admissible $P$. Thus positivity uniform in the number of blocks is exactly the outstanding issue.

For large even $B$ the elementary rate bound can be sharpened to
```math
 \kappa_B\ge (1-2/B)\sigma_B,\qquad
 \sigma_B=-B^{-1}\log\left(8^{-B}\sum_{j=0}^B\binom Bj^3\right)
        =B^{-1}\left(\log B+\log(\pi\sqrt3/2)+o(1)\right).
```
Indeed the fixed-factor extremal theorem bounds each triple probability by $e^{-BD\sigma_B}$. At fixed $B$ choose the log-measure cutoff $s=2\sigma_B$. The published count for measure at most $e^s$ has logarithm at most $(s+o(1))D$ as $D\to\infty$. Above the cutoff, revealing the first difference again costs only $m e^{-mI(s)}$. Since $I(s)/s\to1$, this second contribution has decay rate greater than $\sigma_B$ for all sufficiently large $B$. The first gives the stated estimate. Uniform positivity as $B$ grows would require a further gain. [Exact fixed-factor extremum and binomial asymptotic](the-largest-three-word-return-at-a-fixed-factor-degree.md) · [Published fixed-measure count, equation (3)](https://nyjm.albany.edu/j/2024/30-37p.pdf#page=2)

## An exact example with three shared-baseline masks

Let $L=T^{10}+T^9-T^7-T^6-T^5-T^4-T^3+T+1$, $F=L(T^3)$, $J=1-T^{31}-T^{93}$ and $D_1=FJ$. For each of the eight length-three binary polynomials $V$ take $D_2=D_1+T^{128}FV$. Both differences have coefficients of absolute value at most one. They can be realized with one common baseline word because the original supports agree below position 128, and the three correction lanes above it are disjoint. Rational polynomial arithmetic gives $F$ irreducible of degree 30. For $V=0$ the monic gcd has degree 123 and contains a noncyclotomic factor of $J$ since $J$ has a real root between zero and one. For the other seven choices the monic gcd is exactly $F$. This checks the local operation used in the proof. The unresolved estimate is a positive lower bound for $\lambda_3(\alpha)$ uniform over nontorsion units.

