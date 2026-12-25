# Binary collisions and the image of multiplication in a finite abelian group

## A bound for one sum

Take an odd prime $p$, $n=\lceil\log_2p\rceil$ and $x$ of multiplicative order at least $n$ in the prime field. A word $b$ of $n$ bits gives the sum $\sum_{i<n}b_i x^i$. Let $F$ be **any** nonempty set of words giving the same sum. Put

~~~math
            a(F)=\frac1n\ln\frac{2^n}{|F|}.
~~~

When $F$ is a largest class of equal sums, a lower bound on $a(F)$ is a lower bound on the log number of distinct subset sums per bit.

Choose $b^0\in F$. Form the monic gcd of all nonzero differences $\sum_{i<n}(b_i-b_i^0)T^i$ with $b\in F$. This is independent of the chosen word by subtraction. Keep each distinct irreducible factor just once, omitting $T$ and the cyclotomic factors. Call the product $Q$, with $Q=1$ also for a singleton. Put

~~~math
      r=\deg Q,\qquad C=\mathbb Z[T]/(Q,Q'),\qquad
      N(k)=|kC|\quad(k\ge1).
~~~

Here $Q'$ is the formal derivative and we use the additive group of the quotient. It is finite since $Q$ is monic and squarefree. For $r>0$ the Smith factors $b_1,\ldots,b_r$ of multiplication by $Q'$ modulo $Q$ give

~~~math
                    N(k)=\prod_{i=1}^r\frac{b_i}{\gcd(b_i,k)}.         \tag{1}
~~~

Both ordinary differences and their position-weighted versions vanish in $C$. Indeed for $Q\mid f$ we have $f,Tf'\in (Q,Q')$. Taking this quotient also imposes the relations from **all** polynomial multiples of $Q$.

**Spectral input.** The bounds below use [Jha and Thangadurai, Theorem 1.2](https://arxiv.org/pdf/2612.33963#page=2), which takes [OpenAI, Absolute spectral height inequalities, Theorem 2.1](https://github.com/openai/math/blob/25d68c071b4859f800ddbe07a3d51f37830104d2/preprints/Absolute-spectral-height-inequalities-on-the-projective-line-December-14-2026/paper.pdf) as a hypothesis. We use that preprint result as an external input. Write $\kappa=0.215788318572119$.

**Theorem.** For every such $F$ with $r>0$, at every prime and for every positive integer $k$,

~~~math
 \boxed{\displaystyle
        a(F)>\frac{1-\exp\big((\ln N(k)-\kappa r)/k\big)}2 .}          \tag{2}
~~~

In particular, fix any $B\ge1$. If

~~~math
             r>0,\qquad
             \exists\,1\le k\le Br\quad N(k)\le \exp(r/10),           \tag{3}
~~~

then $|F|\le2^n\exp(-0.054n/B)$. For $r>0$ this includes any $C$ of exponent at most $Br$, by taking $k$ equal to that exponent. For a largest class the original word therefore has **at least $\exp(0.054n/B)$ distinct sums**. One can use the gcd over all classes together in (2) and (3) as well, since every difference in the largest class is still divisible by the resulting $Q$.

We give a [bound when the gcd gives no factor](#when-the-gcd-gives-no-factor) and a [version valid at every prime](#a-positive-rate-at-every-prime-after-splitting-classes) with a specified way of splitting a class. The latter test requires only one class of equal words and the chosen $B$.

## The arithmetic estimate for the finite group

We prove for **every** monic squarefree $Q$ of positive degree with unit constant term and no cyclotomic factors that

~~~math
          \boxed{\displaystyle
            2k\ln M(Q)+\ln|kC|>\kappa\deg Q.}                       \tag{4}
~~~

Here $M$ denotes Mahler measure. Factor $Q=\prod_i P_i$ over the rationals, take $\alpha_i$ a root of $P_i$, and put $K_i=\mathbb Q(\alpha_i)$ and $d_i=\deg P_i$. For a prime ideal $\mathfrak p$ of $K_i$ let $v_{\mathfrak p}$ take value one on a uniformizer, and put $a_{\mathfrak p}=v_{\mathfrak p}(\mathfrak D_{K_i})$ for the exponent of the different. Write $q_{\mathfrak p}$ for the residue field size and $z_+=\max(z,0)$.

The spectral input applied to $\alpha_i$ and multiplied by $d_i$ reads

~~~math
   2k\ln M(P_i)+\sum_{\mathfrak p}
            (a_{\mathfrak p}-v_{\mathfrak p}(k))_+\ln q_{\mathfrak p}
                    > \kappa d_i .                                  \tag{5}
~~~

Indeed the normalized local weights times the normalized valuations in that theorem become $v_{\mathfrak p}\ln q_{\mathfrak p}$ after multiplication by $d_i$. Each $\alpha_i$ has infinite order.

Embed $O=\mathbb Z[T]/(Q)$ into $R=\prod_i\mathcal O_{K_i}$ by evaluation and use duals under the sum of field traces. We have

~~~math
             O\subseteq R\subseteq R^\vee\subseteq O^\vee
                          =\frac{1}{Q'}O .
~~~

Indeed the trace of $f/Q'$ is the coefficient of $T^{r-1}$ in the remainder of $f$ by Lagrange interpolation at the $r$ distinct roots. Applying this to the products of power basis elements gives a pairing with ones on the antidiagonal and zeros before it. Its matrix is unimodular. This proves the last equality even for reducible $Q$.

Dividing by $Q'$ identifies $C$ with $O^\vee/O$. In a finite abelian group $G$ with subgroup $U$ we have $`|kG|\ge |kU|\,|k(G/U)|`$ by taking the kernel and image of the quotient map on $kG$. In the chain above the two outer quotients are dual by the trace pairing, so they give the same image sizes. Thus

~~~math
        \ln |kC|\ge 2\ln |k(R/O)|+\ln |k(R^\vee/R)|.
~~~

The last term is exactly the sum of all the local terms in (5). Locally the inverse different is the fractional ideal of valuation $-a_{\mathfrak p}$, and adding the local integer ring to its $k$-multiple leaves the valuation $-(a_{\mathfrak p}-v_{\mathfrak p}(k))_+$. Summing (5) therefore proves the stronger form

~~~math
         2k\ln M(Q)+\ln|kC|>\kappa r+2\ln|k(R/O)|.                  \tag{6}
~~~

Consequently one can replace $N(k)$ in (2) and (3) throughout by the smaller quantity

~~~math
                  \frac{|kC|}{|k(R/O)|^2}.
~~~

It also suffices to divide by the square of the image size in the subgroup $(\prod_i\mathbb Z[\alpha_i])/O$, computable by taking the remainders of the power basis at the separate factors. The first correction accounts for the entire index in the ring of integers.

## From a single class to the estimate

The polynomial $Q$ is monic integral with unit constant term since the nonzero differences after removing powers of $T$ have both endpoint coefficients of absolute value one. All words of $F$ give a single remainder modulo $Q$. With $H=\ln M(Q)$ the [variance bound (4)](changing-one-power-sum-at-a-time-after-deleting-binary-words.md#a-bound-for-one-simultaneous-fiber) gives

~~~math
                        a(F)\ge(1-e^{-2H})/2 .                        \tag{7}
~~~

Here is the argument. Choose a word of $F$ uniformly and write $S_j=2b_j-1$. Let $u_j$ be the conditional mean of $S_j$ given the preceding signs, $e_j=S_j-u_j$ and $v_j=\mathbb E e_j^2$. The errors are orthogonal. For $v_j>0$ the polynomial

~~~math
               \sum_{\ell=j}^{n-1}
                  \frac{\mathbb E(e_j S_\ell)}{v_j}T^{\ell-j}
~~~

has constant term one and vanishes at every root of $Q$ by the common remainder. Jensen's formula on the circle and Parseval give a squared coefficient norm at least $e^{2H}$, using the interior roots and the unit constant term. Bessel's inequality on the $S_\ell$ against the normalized errors gives $n\ge e^{2H}\sum_j v_j$. The entropy of a sign of mean $u$ is at most $\ln2-u^2/2$. Summing the conditional entropies and using $\mathbb E u_j^2=1-v_j$ proves (7).

Combining (4) and (7) proves (2). Under (3), concavity gives

~~~math
        a(F)>\frac{1-e^{-(\kappa-0.1)/B}}{2}
               \ge\frac{1-e^{-(\kappa-0.1)}}{2B}>\frac{0.054}B.
~~~

For example take $p=1031$, $x=652$ of order $1030$ and the class of words giving $187$. Of the $2048$ words, six give this sum. Their difference gcd is $T^3-T^2-T-1$, with Smith factors $1,2,22$. Thus $|C|=44$, $N(2)=11$ and $N(22)=1$. The calculation illustrates why we allow taking the gcd on just the chosen class. At this input the gcd taken over all classes is one.

## When the gcd gives no factor

Fix $\eta>0$. For every sufficiently large $n$, outside at most $2^{\eta n}$ primes of bit length $n$, the case $r=0$ implies $a(F)\ge c_\eta>0$ simultaneously for every eligible $x$ and class $F$. Indeed apply [simultaneous recovery (1)–(2)](../2026-12-18/simultaneous-recovery-of-all-binary-collision-multiplicities-at-slow-multipliers.md) with width $n$, digit bound one and a fixed threshold $g<\ln2$ so small that $C_0\sqrt{g\ln(1/g)}<\eta\ln 2$ for the absolute constant $C_0$ there. For $a(F)\le g$ the largest class also meets this threshold. Every difference is divisible by the same minimal polynomial of a nontorsion algebraic unit, and $|F|>1$. This forces $r>0$.

At every sufficiently large prime, $r=0$ implies

~~~math
                    a(F)\gg(\ln\ln n/\ln n)^{3/4}.                   \tag{8}
~~~

Indeed write $s$ for the log number of sums per bit. By the [binary support comparison (1)](../2026-12-18/the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md), $s\le96a(F)$. Suppose $s\le c(\ln\ln n/\ln n)^{3/4}$ with $c$ sufficiently small. The [all-prime degree estimate (1)](../2026-12-24/a-lower-bound-at-every-doubling-before-the-prime-cycle-fills.md#the-slope-of-the-digit-counts) gives a nontorsion unit $\alpha$ reducing to $x$, with $\ln M(\alpha)\le s$ and degree $d\ll ns^{4/3}/\ln(1/s)$. Thus $d\ln n+ns<\ln p$. Every binary difference vanishing modulo $p$ vanishes at $\alpha$ since otherwise its absolute norm would be at least $p$ and at most $n^d e^{ns}$. This forces $r>0$ whenever $|F|>1$. A singleton satisfies (8) directly.

Both results hold as well for the gcd over all classes with $F$ a largest class.

## A positive rate at every prime after splitting classes

Fix $B\ge1$, put $j=20+\lceil\log_2 B\rceil$ and $t=j\ln2$. Generate the integer lattice $L$ by the differences from the chosen $F$ in coefficient coordinates. Among the sublattices $M\subseteq L$ minimize

~~~math
            (n-\mathrm{rank}\,M)t+\ln\det M
~~~

with greatest rank in a tie. The determinant is Euclidean covolume in the span. This is a finite choice since the comparison with the zero lattice bounds the integer squared norms of the exterior products of bases. At a fixed span a minimizer is saturated in $L$. Equivalently minimize the integers $`4^{j(n-\mathrm{rank}\,M)}(\det M)^2`$.

Split $F$ according to the cosets of $M$, so two words stay together exactly when their difference belongs to $M$. Calculate $Q,r,C$ from any largest part $F'$.

**Theorem.** At every sufficiently large prime, if $r=0$ or (3) holds on $F'$, then $a(F)\ge c_1/B$ with an absolute $c_1>0$. In the case (3) alone one can take $0.053$ for $c_1$.

To bound the splitting, project $L$ perpendicularly off the span of $M$, obtaining a lattice $\Gamma$. Its kernel in $L$ is $M$ by saturation. Every positive rank-$`h`$ sublattice of $\Gamma$ has covolume greater than $e^{ht}$ by lifting it and adjoining $M$ in the minimum. Subtract one fixed member of $F$. The projected differences have length at most $\sqrt n$ and distinguish its new classes.

The scaled lattice $e^{-t}\Gamma$ has every subdeterminant at least one. Apply the [Gaussian estimate (2)](../2026-12-18/the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md#a-gaussian-bound-relative-to-the-integer-lattice) with variance $1/(8\pi\mathrm e t)$. The log count of scaled vectors of length at most $\sqrt n e^{-t}$ is at most

~~~math
         4\pi\mathrm e\,nt e^{-2t}-n\ln(1-e^{-2t})\le40nt e^{-2t}.
~~~

Consequently $a(F')\le a(F)+\epsilon$ with $\epsilon=40t e^{-2t}\le 10^{-6}/B$. This and (2) prove the claim in case (3).

Now suppose $a(F)<c_1/B$. In the [exact lattice profile theorem (1)–(4)](../2026-12-18/exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md) the original parameter $b$ satisfies $b\le48a(F)$ by the largest atom bound. Thus $t\le\ln(1/b)/(256b)$ for sufficiently small absolute $c_1$, uniformly in $B\ge1$. By [nesting of the minimizing spans](../2026-12-18/exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md#the-minimizing-spans), $M$ lies in the greatest-rank minimizer for the full congruence kernel at $t$. The profile theorem places that minimizer in the kernel of evaluation at a nontorsion algebraic unit. Therefore all the retained differences vanish at this unit. Since $a(F')<\ln2$ there is a nonzero retained difference. It follows that $r>0$, completing the proof.

## What a largest class forces on every subset of positions

Here is a bound that needs no spectral height estimate. Use a **whole largest** class $F$ and let $Q$ be as above. For any nonempty set of positions $I$ let $Y_I$ be the set of sums at $x$ on $I$. With independent fair bits put

~~~math
       \pi_I=\max_w\Pr\left(\sum_{i\in I} b_iT^i=w\bmod Q\right).
~~~

Then

~~~math
   \boxed{\displaystyle |Y_I|^2\ge |Y_I-Y_I|\ge 1/\pi_I .}           \tag{9}
~~~

Only the differences in $F$ need vanish modulo $Q$. In particular, if $\alpha$ is a root of $Q$, $I$ lies in one residue class modulo $a\ge1$ and $h=\ln M(\alpha^a)$, then

~~~math
        \ln |Y_I|\ge \tfrac14(1-e^{-2h})|I| .                         \tag{10}
~~~

This gives exponential growth on **every subset** of such a progression when $h$ is bounded below. For example, if distinct conjugates of $\alpha$ have no root of unity quotient, then $h=a\ln M(\alpha)$, since powering identifies no conjugates. At every stride $a\ge1/\ln M(\alpha)$ the rate in (10) exceeds $0.21$.

To see (10), a fixed remainder determines the reading at $\alpha$. Divide out the initial power and use the variance proof of (7) at $\alpha^a$ on the selected positions. In that proof index the signs in increasing order, replacing $\ell-j$ in the polynomial by the actual gap in progression indices. The exponents remain distinct, so Parseval and the rest of the proof apply without change.

**Proof of (9).** Draw a word uniformly from $F$. Let $W$ be its bits on $I$, and let $U$ be $m=|I|$ independent fair bits independent of the word. Write $D$ for the reading on $I$ of $W-U$. We have the stronger assertion

~~~math
                      \max_z\Pr(D=z)\le\pi_I .
~~~

Replace $W$ by $U$. At a prescribed $D=z$ the new word has prescribed sum, so there are at most $|F|$ new words by maximality. Each determines $U$ and the original outside bits. The possible original patterns $W$ for that new word all have the same remainder modulo $Q$, giving at most $2^m\pi_I$ choices. Divide by $2^m|F|$. The support of $D$ lies in $Y_I-Y_I$, proving (9).

One cannot simply use $|Y_I|$ in place of $|Y_I-Y_I|$ in (9). For $p=5$, $x=2$, the largest class of sum $1$ has supports $`\{0\}`$ and $`\{1,2\}`$, giving $Q=T^2+T-1$. With $`I=\{0,2\}`$ the four remainders are distinct but there are only three readings in the prime field.

### After splitting the class

Starting from a whole largest class $F$, use the largest part $F'$ and its $Q$ from the lattice construction above. For disjoint nonempty sets $I_1,\ldots,I_b$ we have

~~~math
 \sum_{i=1}^b\big(-\ln\pi_{I_i}-\ln |Y_{I_i}-Y_{I_i}|\big)
   \le \ln(|F|/|F'|)+\epsilon\sum_{i=1}^b |I_i|
   \le 2\epsilon n .                                                  \tag{11}
~~~

This time draw a word uniformly from $F'$ and replace the bits independently on all the indicated sets. For a prescribed vector of changes the new word again has at most $|F|$ choices. To count preimages, in a block $I$ of size $m$ consider all patterns occurring in $F'$ with a prescribed local reading. Differences from one such pattern, extended by zeros, belong to $L$ since exchanging the two patterns in a word of $F$ preserves its sum. Their projections lie in the lattice obtained by projecting $L\cap\mathbb Z^I$ off the span of $M$. It has rank at most $m$, is a sublattice of $\Gamma$, and the projected differences have length at most $\sqrt m$. The same Gaussian bound used above with $m$ in place of $n$ gives at most $\exp(\epsilon m)$ projections. Within a projection the exchange now stays in $F'$, so one remainder suffices there. Thus at most $\exp(\epsilon m)2^m\pi_I$ original patterns can occur in that block. Multiply these bounds and divide by the number of input pairs. Each vector of changes has probability at most

~~~math
                 \frac{|F|}{|F'|}\prod_i e^{\epsilon |I_i|}\pi_{I_i}.
~~~

Bounding the support by the product of the difference set sizes proves (11).

On an interval of length $m$, $\pi_I\le 2^{-\min(m,r)}$ since any $r$ consecutive powers form a basis modulo $Q$ and $T$ is a unit there. Write $Y_m$ for the first $m$ positions. Taking $\lfloor n/m\rfloor$ successive blocks, whose difference sets differ only by scaling, gives for $1\le m\le n$

~~~math
       \min(m,r)\ln2\le\ln|Y_m-Y_m|+4\epsilon m .                    \tag{12}
~~~

For the original $F$ the error is zero by (9).

### Recovering the count itself at small rates

Return to the original largest class. On any arithmetic progression $I$ of $m$ positions let $S=\ln |Y_I|$, $s=S/m$ and $L=\ln(1/s)$. For sufficiently small $s$ we have

~~~math
             \boxed{\displaystyle -\ln\pi_I\le S+O(Ss^{1/20}).}       \tag{12a}
~~~

Thus the factor two in the logarithmic comparison from (9) drops to $1+O(s^{1/20})$ on these progressions. In particular for a full progression of stride $a$, (10) improves to $s(1+O(s^{1/20}))\ge (1-e^{-2h})/2$.

Here are the details. For any set $I$ and any sublattice $J$ of its integer relations at $x$, put $`b=m-\mathrm{rank}\,J`$. We claim

~~~math
 -\ln\pi_I\le \ln\det J+
       \frac b2\ln\left(2\pi\mathrm e
         \left(\frac{S}{b}+\frac{\ln2}{2}+\frac13\right)\right),       \tag{12b}
~~~

with the second term zero when $b=0$. Use the variables $W,U,D$ in the proof of (9). The probability of any pattern of $W$ is at most $e^S2^{-m}$. Indeed let $R_0$ be the largest number of outside patterns giving one sum. Combining these with a largest local class shows $`|F|\ge R_0\,2^me^{-S}`$, while a pattern has at most $R_0$ completions in $F$.

Let $E$ be the orthogonal projection off the span of $J$ in orthonormal coordinates. For fair $U$ we have

~~~math
     \mathbb E \exp(\|E(U-\mathbf 1/2)\|^2)\le 2^{b/2}.
~~~

To see this, average $`\exp(\sqrt2\,g\cdot E(U-\mathbf 1/2))`$ over a standard Gaussian $g$ in dimension $b$. Averaging over $U$ first and using $\cosh t\le e^{t^2/2}$ bounds the result by $`\mathbb E\exp(\|g\|^2/4)=2^{b/2}`$. The probability bound on $W$ and Jensen's inequality now give $`\mathbb E\|E(W-\mathbf 1/2)\|^2\le S+(b/2)\ln 2`$. Independence gives

~~~math
           \mathbb E\|E(W-U)\|^2\le S+(b/2)\ln2+b/4.
~~~

To encode $D$, it suffices to specify $W-U$ modulo $J$. Put $`J_0=\mathbb Z^m\cap\mathrm{span}\,J`$. After specifying $E(W-U)$ there are at most $[J_0:J]$ labels left. The projected lattice $\mathcal L=E\mathbb Z^m$ has determinant $1/\det J_0$ by completing a basis of $J_0$. For $b>0$ take a sublattice $\mathcal L_0$ generated by $b$ independent columns of $E$. Encode the coset modulo $\mathcal L_0$ at entropy cost at most $\ln[\mathcal L:\mathcal L_0]$. Add independent noise uniform on the centered basis cell of $\mathcal L_0$. Within each coset the cells are disjoint, so the remaining discrete entropy equals the conditional differential entropy after adding noise minus $\ln\det\mathcal L_0$. The noise adds at most $b/12$ to the second moment since every column has length at most one. The average conditional differential entropy is bounded by the unconditional one, which is at most the Gaussian entropy for that second moment. The three lattice terms total $\ln\det J$. Since the Shannon entropy of $D$ is at least $-\ln\pi_I$ by the pointwise bound in (9), this proves (12b). For $b=0$ use the $[\mathbb Z^m:J]$ labels directly.

On a progression, divide by the initial power of $x$ and use the multiplier $x^a$. By the [lattice estimate (1) at digit cap one](../2026-12-23/a-power-saving-at-saturation-for-every-prime-and-every-alphabet.md#counts-at-one-multiplier) we can choose $J$ with

~~~math
              \ln\det J+b(L/2-C)\le S+O(Ss^{1/20})
~~~

for an absolute $C$. In (12b) the second term is at most $bL/40+O(Ss^{1/20})$ for large $L$. Indeed use $\ln u\le vu-1-\ln v$ with $v=e^{-L/20}$ and absorb the constant times $bv$ into $b/2$. This gives (12a), even with a saving of $(19L/40-C)b$ on its right side.

## Why no fixed multiplier budget works on every input

For a polynomial $Q$ of degree $r>0$ let $I_Q(k)=|kC|/|k(R/O)|^2$ be the corrected quantity in (6).

**Theorem.** There are examples of arbitrarily large degree $d$ at arbitrarily large primes for each such degree, with $x$ of order at least $n$ and **more than $\exp(0.20n)$ distinct sums**, such that

~~~math
         d\le r<10d,\qquad
         I_Q(k)>\exp(r/10)\qquad(1\le k\le\exp(d/10)).                \tag{13}
~~~

This holds for every largest class, for every largest part after the split for any $B\ge1$, and for the gcd taken across all classes. In particular, for each fixed $B$, both versions of (3) fail throughout $1\le k\le Br$ once $d$ is large enough. The examples come from reciprocal irreducible polynomials with a single root outside the unit circle. Their proof uses no spectral height theorem.

### A reciprocal family

Let $f=T^3-T-1$, $g=T^3f(1/T)=1-T^2-T^3$ and $D_j=T^jf+g$. Let $j$ tend to infinity through multiples of $\mathrm{lcm}(1,\ldots,288)$. We show that

~~~math
                P=D_j/(T+1),\qquad d=j+2
~~~

is the minimal polynomial of a real $\beta>1$ tending to the real root $\theta$ of $f$, with $1.32<\theta<53/40$ by evaluating $f$ at the two endpoints. The other roots of $f$ form a pair of modulus $\theta^{-1/2}$. On the unit circle $T^jf/g$ has modulus one, argument derivative $j+O(1)$ in the angle and winding number $j+2-1=j+1$. It passes through $-1$ exactly $j+1$ times, all simply. Near $\theta$ the function $f+T^{-j}g$ converges uniformly to $f$, giving a real root $\beta\to\theta$ by sign change. This root and its reciprocal exhaust the remaining degree.

For completeness let $\zeta$ be a root of unity of order $v$ with $D_j(\zeta)=0$, and put $U=-g/f$. Then $\zeta^j=U(\zeta)$. According as $v$ is odd, twice an odd number, or divisible by four, a conjugate of $\zeta$ is $\zeta^2,-\zeta^2$ or $-\zeta$, respectively. These are powers with exponents coprime to $v$. Thus for one of $(\eta,a)=(1,2),(-1,2),(-1,1)$ we have

~~~math
                  U(\eta\zeta^a)=U(\zeta)^a
~~~

since $j$ is even. Clearing denominators gives a nonzero polynomial of degree at most $12$, as $U(T)=1-T+O(T^2)$ gives different linear terms on the two sides. Hence $\varphi(v)\le12$ and $v\le288$ by $\varphi(v)^2\ge v/2$, checked on prime powers. Thus $\zeta^j=1$ and $f+g=-T(T+1)$ leaves just $-1$.

The two off-circle roots lie in the same irreducible factor, since every factor has constant term of modulus one. All other factors are cyclotomic by Kronecker's theorem. This proves the claim about $P$. No two roots of $P$ have a root of unity quotient, since an automorphism sending the first to $\beta$ would give a second root of the same modulus.

### Six generators and the discriminant

Write $H=\ln\beta$, $`\Delta=|\mathrm{disc}\,P|`$ and $C_P=\mathbb Z[T]/(P,P')$. Over every prime field $\gcd(P,P')$ divides

~~~math
        (jf+Tf')D_j-TfD_j'=jfg+T(f'g-fg').
~~~

The right side has degree at most six and is nonzero modulo every prime. Its constant is $-j$ and when that vanishes its linear coefficient is $-1$. Therefore $C_P/\ell C_P$ has dimension at most six at every prime $\ell$. The finite abelian group $C_P$ and every subquotient require at most six generators.

We also have

~~~math
              \ln\Delta=d\ln d+2dH+O(\ln d).                         \tag{14}
~~~

Indeed $\prod_{D_j(z)=0}|g(z)|=1$ by the resultant with $g$. Modulo $g$, $D_j$ becomes $T^jf$ and $f$ becomes $-T(T+1)$, with $|g(0)|=|g(-1)|=1$. At $\beta$ we have $|g(\beta)|\asymp1$ and at $\beta^{-1}$ we have $|g(\beta^{-1})|\asymp\beta^{-j}$. On each circle root the argument derivative gives $|D_j'(z)|=|g(z)|(j+O(1))$ uniformly. At $\beta$ the derivative has size comparable to $\beta^j$ since $f'(\theta)\ne0$, and at $\beta^{-1}$ it has size comparable to one by reciprocity. Multiplying gives

~~~math
            \ln|\mathrm{disc}\,D_j|=(j+1)\ln j+2jH+O(1).
~~~

Removing $T+1$ divides the discriminant by $|D_j'(-1)|^2\asymp j^2$, proving (14).

### Passing to the original prime and bounding the degree of its gcd

For each fixed $j$ there are arbitrarily large primes $p$ admitting a root $x$ of $P$. Given a finite list of primes, evaluate $P$ at large multiples of their product. The values have absolute value greater than one and are coprime to the list. At sufficiently large such $p$, the partitions of the $n$-bit words by readings at $x$ and at $\beta$ coincide. Indeed if a signed difference is nonzero at $\beta$, its absolute norm is at most $n^d e^{nH}<p$, since $d$ is fixed and $H<\ln 2$. Vanishing at $x$ would make the norm divisible by $p$. Applying the same argument to $T^i-1$ for $1\le i<n$ gives the order requirement.

By (7) applied to the common reading at $\beta$, $a(F)\ge(1-e^{-2H})/2>0.20$ for large $j$. Every nonzero difference at a common sum is divisible by $P$. The class and each largest part have at least two elements for sufficiently large $p$. Indeed the readings at $\beta$ lie in the fixed lattice of $\mathbb Z[\beta]$ in its real and complex embeddings, in a box of volume $O_d(\beta^n n^{d-2})$ even after adding a fixed fundamental cell. This follows from geometric summation at $\beta,\beta^{-1}$ and the bound $n$ at all other embeddings. Thus $|F|\gg_d 2^n\beta^{-n}n^{2-d}$ and $|F'|\ge e^{-10^{-6}n}|F|$. In particular $P\mid Q$ and $r\ge d$.

To bound $r$ above, take $m=10d\le n$. We claim

~~~math
             \ln|Y_m-Y_m| \le
                 (10\ln\theta+\ln 10+1/2+\ln 3+o(1))d < 6.72d .     \tag{15}
~~~

Use the embedding coordinates of $\mathbb Z[\beta]$ with $\sqrt2$ times the real and imaginary parts at each complex pair, so the power basis has covolume $\sqrt\Delta$. Let $V$ have the first $m$ power columns $v_i$ in these coordinates, and $Z=\sum_{i<m}[0,v_i]$. Signed sums are lattice points in $Z-Z$. Adding a half-open fundamental cell on the first $d$ columns to each gives disjoint sets in a translate of $3Z$. By the [zonotope volume formula](../2026-12-18/the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md#counting-the-projected-cube), Cauchy–Schwarz on the minors and Cauchy–Binet,

~~~math
       |Y_m-Y_m|\sqrt\Delta
         \le 3^d\,\mathrm{vol}(Z)
         \le 3^d\sqrt{\binom md}\sqrt{\det(VV^{\mathsf T})}.
~~~

Changing the paired coordinates unitarily to conjugate rows, all rows have length at most $\sqrt m$ except the expanding one, of length at most $`\sqrt m\,\beta^m`$. Hadamard, (14) and $\binom md\le(em/d)^d$ give (15), even discarding the saving $dH$ from (14). Since $10\ln 2>6.93$, (12) forces $r<10d$. The gcd taken over all classes divides the one from a largest class, so the same bound applies there.

### The obstruction persists after correcting the index

Let $K=\mathbb Q(\beta)$ and $G=\mathcal O_K^\vee/\mathcal O_K$. It is a subquotient of $C_P$ by the trace filtration above. The same filtration for $Q$ includes $G$ as a direct summand of $R^\vee/R$, since $P\mid Q$. Hence

~~~math
              I_Q(k)\ge |kG|\ge |\mathrm{disc}\,K|/k^6 .             \tag{16}
~~~

The second inequality uses the six generators to bound the kernel of multiplication by $k$.

For clarity, the elementary discriminant estimate here is

~~~math
   |\mathrm{disc}\,K|\ge
         \left(\frac{\pi}{4}\right)^{2r_2}
         \left(\frac{d^d}{d!}\right)^2
       \ge \exp((2+\ln(\pi/4)-o(1))d),
~~~

where $r_2$ is the number of conjugate pairs. In the same normalized coordinates the ball $\sum_\sigma |z_\sigma|\le u$, summing both complex embeddings of each pair, has volume $2^{d-2r_2}\pi^{r_2}u^d/d!$ by polar integration. For $u<d$ it contains no nonzero algebraic integer by the arithmetic-geometric mean inequality on the norm. Translates of the half-sized ball by the integer lattice are disjoint, so its volume is at most $`\sqrt{|\mathrm{disc}\,K|}`$. Letting $u$ increase to $d$ gives the estimate.

Now $2+\ln(\pi/4)-0.6>1$. Thus (16) exceeds $e^d$ for every $1\le k\le e^{d/10}$ and all sufficiently large $d$. Since $r<10d$, this proves (13).

## What remains

If uniform exponential growth fails, take largest classes with $a(F)\to0$. For each fixed $B$ their largest parts above must eventually have $r>0$ and $|kC|>\exp(r/10)$ simultaneously for all $1\le k\le Br$. The same conclusion holds for the corrected image sizes after (6). The family in (13) defeats this test even at a positive rate. A proof using (3) would have to exploit slow growth, or bound growth separately when the test fails. The uniform bound at stride one remains open.
