# A spectral sieve for reciprocal factors of prime-field collision masks

Fix an odd prime $p$, a nonzero multiplier $x$, and the original width $n=\lfloor\log_2 p\rfloor+1$. For independent fair binary words $U,V$, let $C$ be the event that their ordinary subset sums at $x$ agree. Write $\rho=\Pr(C)$ and $E=\ln(1/\rho)$. The positions where the words differ give the binary polynomial $W=U+V$ in $\mathbb F_2[T]_{<n}$. The signs of the integral differences have disappeared in $W$.

Call a monic binary polynomial reciprocal if its constant term is one and reversing its coefficients gives the same polynomial. The indecomposable reciprocal polynomials are the self-reciprocal irreducibles and the products $`ff^*`$ of two distinct irreducibles interchanged by reversal. Here $`f^*`$ denotes reversal, and $f$ is monic with constant term one. This classification follows by factoring and applying reversal to the multiset of irreducibles. The indecomposable polynomials are pairwise relatively prime.

For **all** these indecomposable factors of degree at least $D\ge1$ taken together, at every prime and multiplier,

```math
 \Pr(\text{some such factor divides }W\mid C)
 \le O(2^{-D/2})+
 \frac{1-\rho}{\rho}\left(\frac1{2^D-1}+O(2^{-n/4})\right)+O(2^{-n}).
                                                                    \tag{1}
```

The zero word is counted as divisible by every factor. The constants are absolute. In particular if $E=o(n)$ and $D\ge E/\ln2+v$, with $v\to\infty$, the probability tends to zero. This compares the observed collision against a single threshold even when its binary factors can vary from one collision to another. Different primes can be treated separately, including possible exceptional primes.

The result uses the spectrum of the graph on words joined when their disagreement mask avoids a prescribed family of reciprocal divisors. Its least eigenvalue can be determined with absolute error $O(2^{-n/4})$. The estimate is optimal to that accuracy even if the allowed steps are reweighted. This graph complements the graph which specifies only the number of two-bit letters changed. [The fixed-distance graph](one-prescribed-even-number-of-nonzero-blocks-detects-full-word-collisions.md)

## The spectrum for a prescribed family

Let $\mathcal A$ be any nonempty family of distinct pairwise coprime monic reciprocal polynomials of positive degree over $\mathbb F_2$. They may themselves be reducible and may have repeated factors. The family can vary with $n$. Let $G$ be the set of words divisible by none of them. Word addition is bitwise. Choose a step uniformly from $G$ and put $g=|G|/2^n$. Write $`d_*`$ for the smallest degree in $\mathcal A$ and

```math
                    g_\infty=\prod_{A\in\mathcal A}(1-2^{-\deg A}).
```

All the steps are nonzero because the zero word is divisible by each member of a nonempty family. The normalized adjacency eigenvalues at characters $a\in\mathbb F_2^n$ are $\lambda(a)=\mathbb E_{W\in G}(-1)^{a\cdot W}$. Then $g=g_\infty+O(2^{-n/2})$. At each nonconstant character one of the following holds.

- There is a nonempty finite subset $I$ of the family such that
  $\lambda(a)=\prod_{A\in I}[-1/(2^{\deg A}-1)]+O(2^{-n/4})$.
- $|\lambda(a)|=O(2^{-n/4})$.

All errors are uniform in the family and the character. For $`d_*\le n`$ this gives the two-sided bound

```math
 -\frac1{2^{d_*}-1}-O(2^{-n/4})
            \le \lambda_{\min}\le -\frac1{2^{d_*}-1}.                \tag{2}
```

If the family is finite with total degree at most $n$, the error in the spectral formula vanishes. The Chinese remainder map onto the product of the quotients by its members is surjective. Its allowed residues are independent uniform nonzero elements, and every character outside this quotient has mean zero. The upper bound in (2) is valid for every probability law supported on $G$. When $`d_*>n`$ the graph allows all nonzero differences and its nonconstant eigenvalues are exactly $-1/(2^n-1)$.

## Counting divisors seen by a character

For a product $Q$ of distinct members of $\mathcal A$, put $`\mu(Q)=(-1)^{\#\text{members}}`$, with $\mu(1)=1$. Different subsets have different products by coprimality. A reciprocal polynomial of degree $r$ has precisely $\lfloor r/2\rfloor$ free bits, so the number of products of degree $r$ is at most $2^{\lfloor r/2\rfloor}$. Consequently

```math
          \sum_{Q:\deg Q\ge m}2^{-\deg Q}\ll 2^{-m/2}.
```

The sum is over these products, including repetitions of degrees. The same estimate for the single members ensures $g_\infty$ is bounded away from zero by an absolute constant since the sum of $2^{-\deg A}$ is absolutely bounded, and each factor is at least $1/2$.

For a nonzero mask of degree below $n$, inclusion–exclusion for $1_G$ is exact with just the products $Q$ of degree below $n$. At zero, this truncated sum can err in magnitude by at most $\sum_{r<n}2^{\lfloor r/2\rfloor}\ll 2^{n/2}$. For uniform words its contribution to any Fourier coefficient is $O(2^{-n/2})$. If $m=\deg Q<n$, the multiples of $Q$ in the word space have codimension $m$. Thus the unnormalized Fourier coefficient is

```math
 g\lambda(a)=\sum_{Q:\deg Q\lt n}\mu(Q)2^{-\deg Q}
  1_{\{a\cdot (T^iQ)=0\text{ for }0\le i\lt n-\deg Q\}}+O(2^{-n/2}).     \tag{3}
```

At the zero character completing the sum gives $g_\infty$ and the stated error. For $a\ne0$, terms of degree above $n/2$ contribute $O(2^{-n/4})$ absolutely. If none of the remaining products satisfy the tests, this proves the small-eigenvalue alternative.

Otherwise select one such product $Q_0$ of degree $q\le n/2$. The tested equations say precisely that the $n$ bits of $a$ follow its linear recurrence. Extend them to the right by its monic recurrence. The polynomials killing the resulting infinite sequence under the shift form an ideal with monic generator $F$. This follows from polynomial division in $\mathbb F_2[T]$. We have $F\mid Q_0$, $1\le d=\deg F\le q$, and for every polynomial $Q$ with $\deg Q\le n-d$ the tests in (3) hold exactly when $F\mid Q$. Indeed applying $Q$ to the infinite sequence gives another sequence killed by $F$. The tests give at least $d$ initial zeros, which force this new sequence to be zero everywhere.

By coprimality there is a unique smallest subset $I\subseteq\mathcal A$ whose product is divisible by $F$. It is obtained by taking the members of $Q_0$ that contain any irreducible factor of $F$. Every product divisible by $F$ contains all these members and every product containing them is divisible by $F$, including when $F$ has repeated factors. Hence (3) differs by at most $O(2^{-n/4})$ from the absolutely convergent sum

```math
     \sum_{F\mid Q}\mu(Q)2^{-\deg Q}
           =g_\infty\prod_{A\in I}\frac{-1}{2^{\deg A}-1}.
```

Division by $g$ proves the asserted spectrum for all sufficiently large $n$. The finitely many smaller widths are covered by increasing the absolute constant. In particular every negative eigenvalue is bounded below as in (2).

For optimality take $A\in\mathcal A$ of degree $`d_*\le n`$. Reduction of a word modulo $A$ maps onto a space of $`2^{d_*}`$ elements. Every allowed step maps to a nonzero residue. The sum of its character values over the nontrivial characters of this quotient is $-1$ at every step. Therefore their mean eigenvalue for **any** allowed step law equals $`-1/(2^{d_*}-1)`$. This proves the upper side of (2). The argument does not require the quotient to be a field.

## The factor bound in an actual collision

Color each word by its ordinary sum modulo $p$. Along a uniform allowed edge, let $b$ be the probability that both colors agree. Applying the adjacency operator to all the color indicators, their constant components have total squared norm $\rho$ and their full squared norms sum to one. Therefore $b\ge\rho+(1-\rho)\lambda_{\min}$. The identity $\Pr(W\in G,C)=gb$ follows by sampling $U$ and its independent uniform difference from $V$. Consequently

```math
 \Pr(W\notin G\mid C)\le 1-g+
       g\frac{1-\rho}{\rho}\left((2^{d_*}-1)^{-1}+O(2^{-n/4})\right)
                                                                    \tag{4}
```

when $`d_*\le n`$. For $`d_*>n`$ the only forbidden word is zero. In that case the conditional probability is $2^{-n}/\rho$ and is also covered by (1). For the family of all indecomposable factors of degree at least $D$, the union bound on nonzero words gives $1-g\le 2^{-n}+\sum_{r\ge D}2^{\lfloor r/2\rfloor-r}$. Substitution proves (1). Formula (4) works for any word coloring and any family as above.

To see what this excludes at the scale of an actual integral relation, let $Q$ be a monic integral polynomial with constant coefficient $\pm1$ which divides the signed word of at least a fraction $\theta$ of all collisions. Any selected reciprocal divisor $A$ of its binary reduction occurs in at least a fraction $\theta$ of collision masks. The union estimate applies simultaneously even if several possible $Q$ account for different collisions. In particular at a sequence with $E=o(n)$, a positive fraction of collisions cannot be apportioned among factors whose binary reductions have indecomposable reciprocal factors of degree $E/\ln2+\omega(1)$ or more.

The degree scale in (2) matters for the outstanding uniform growth question. The coloring of a word by its residue modulo a degree-$`d`$ forbidden polynomial uses exactly $2^d$ colors and every allowed edge has different colors at its ends. A bound using only the allowed differences and arbitrary color indicators must accommodate this coloring. Establishing the uniform prime-field bound requires information specific to evaluation at a large-order multiplier. The estimate above treats this evaluation exactly but still permits it to encode a growing small-degree quotient.

## The full reciprocal divisor shared by several observed collisions

Composite divisors and their multiplicities can be recovered together by comparing successive collisions. Suppose that distinct words can collide. Draw $k$ independent disagreement masks conditioned on $C$ and on $U\ne V$. Let $D_k$ denote the degree of their largest common reciprocal divisor. It can be computed by stripping the initial monomial from each mask, taking the gcd of the remaining polynomials and their reversals, and reading its degree. Put $L=\log_2(1/(\rho-2^{-n}))$. For all $k\ge1$, $t\ge0$,

```math
           \Pr\{D_k>L+3^{1-k}L+t\}\le C_0\,2^{-t/16}                 \tag{5}
```

with an absolute constant. Thus $1+\lceil\log_3(1+L)\rceil$ independent observed collisions bring the upper bound to $L+1+t$, even when different collisions have different sets of candidate factors. The bound holds at the original multiplier and for arbitrary word colorings. For a **specified** endpoint of fiber size $m\ge2$, fix any one word in that fiber. Sample the other words independently and uniformly from the other $m-1$ possibilities in the same fiber. The same estimate holds for their disagreement masks with $L=\log_2(2^n/(m-1))$.

Here is a version that captures additional information in the ordinary signed sums. Let $\mu$ be the uniform law on all masks, and suppose the nonzero mask law $\nu$ used in each draw satisfies for every mask event $A$,

```math
                  \nu(A)\le (2^L\mu(A))^\gamma,
                  \qquad 1/2\le\gamma\le1,\quad L\ge0.                \tag{6}
```

The two sampling schemes just described satisfy (6) with $\gamma=1$. Indeed the unconditioned disagreement mask is uniform, and conditioning costs at most $1/(\rho-2^{-n})$. In the fixed fiber the mask is uniform on a set of size $m-1$.

For the original modular sum there is a second choice. Independently keep each site with probability $1/2$, let $a$ be the expected collision probability on the retained sites, and put $\Delta=\ln(a/\rho)$. The second-moment inequality for the conditional parity-mask density gives (6) with

```math
 \gamma=1/2,\qquad
 L=\frac{2}{\ln2}\left[\Delta+\ln\frac{\rho}{\rho-2^{-n}}\right].
```

Indeed before excluding the zero mask the density relative to $\mu$ has squared mean at most $e^{2\Delta}$. Apply Cauchy–Schwarz on $A$ and then exclude zero. One may use the smaller of the two applicable thresholds $L$. Earlier independent-sample bounds counted all possible shared factors before seeing any mask. The estimate here counts the possible cofactors of the divisor left by the preceding sample. [Second moment and earlier shared-divisor bound](../2026-12-09/which-reciprocal-factors-can-be-read-from-the-parity-of-a-prime-collision.md)

For one nonzero mask, a uniform-measure union bound over reciprocal polynomials of degree at least $h$ costs at most $C_1 2^{-h/2}$, using their degree counts above. Thus $\Pr(D_1\ge h)\le C_2 2^{\gamma(L-h/2)}$. Now fix the actual common reciprocal divisor of the preceding draws and write $r$ for its degree. If its intersection with the next mask retains reciprocal degree at least $h$, its complementary divisor is reciprocal of some degree $u\le r-h$. Given this complement, the next mask must be divisible by the fixed quotient of degree $r-u$. Under $\mu$ this costs $2^{-(r-u)}$, and there are at most $2^{\lfloor u/2\rfloor}$ candidates for the complement. Summing the geometric series, then applying (6), gives

```math
 \Pr(D_{i+1}\ge h\mid W_1,\ldots,W_i)
       \le C_2 2^{\gamma(L+r/2-3h/2)},\qquad 0\le h\le r.              \tag{7}
```

Thresholds above $r$ have probability zero. For real thresholds a ceiling only improves these bounds. The conditional positive part of $D_{i+1}-L-(r-L)/3$ therefore has tail bounded by $C_2 2^{-3\gamma t/2}$ at height $t$. The positive part of $D_1-2L$ has tail at most $C_2 2^{-\gamma t/2}$. These estimates explain the factor three in (5).

For an explicit iteration, either positive part $Y$ has conditional moment $\mathbb E[2^{zY}\mid\text{past}]\le e^{C_3 z}$ for $0\le z\le1/16$, by integrating the tail bound $C_2 2^{-t/4}$. Put $m_i=L+3^{1-i}L$. Then $D_{i+1}-m_{i+1}\le (D_i-m_i)/3+Y$. Iterating the moment bound at $z,z/3,z/9,\ldots$ costs at most $\exp(3C_3z/2)$, uniformly in $k$. Markov's inequality at $z=1/16$ proves (5).

At a prime where an integral reciprocal factor $Q$ accounts for a fraction $1-\eta$ of distinct collisions, its reduction modulo two survives in the computed divisor with probability at least $1-k\eta$. Thus (5) describes a polynomial obtained from the same observed collisions that contain the arithmetic factor, including accidental common factors and repetitions. This sampling statement supplies an upper bound on its degree. Turning the existence of a growing small-degree factor into a uniform exponential lower bound for the original subset sums remains open.

## A single spurious parity factor can survive many actual collisions

There is an explicit limitation to recovering the exact divisor from random samples at all multipliers. Take odd primes $q\to\infty$, $m=\lceil 2\log_2q\rceil$, and $n=mq$. Take an $n$-bit prime $p\equiv1\pmod q$ and an element $x$ of order $q$. There are such primes throughout this sequence by Siegel–Walfisz on the dyad with modulus $q\le\ln(2^n)$. This example concerns orders below the threshold in the Lehmer problem. [Siegel–Walfisz, Theorem 26](https://www.math.uni-bonn.de/people/assing/lectures/analytic_nt.pdf#page=87)

For large $q$ the full word has exactly the same collisions at $x$ as at a complex primitive $`q`$th root $\zeta$. Indeed any nonzero value of a signed word at $\zeta$ has integer norm of absolute value at most $n^{q-1}<2^{n-1}\le p$. A zero at $x$ would require divisibility of that norm by $p$. Collect the signed digits in the $q$ residue classes of exponents modulo $q$. A collision at $\zeta$ means their integer sums all have a common value $c$, because the minimal polynomial is $\Phi_q=1+T+\cdots+T^{q-1}$. Before conditioning, these sums are independent with probabilities $t_c=4^{-m}\binom{2m}{m+c}$. Consequently the collision probability and the probability of detecting the extra factor are

```math
 \rho=\sum_{c=-m}^m t_c^q,\qquad
 \Pr(T+1\nmid W\mid C,\ U\ne V)
      =\frac{2\sum_{c>0\ {
m odd}}t_c^q}{\rho-2^{-n}}
      =(2+o(1))\left(\frac{m}{m+1}\right)^q .                         \tag{8}
```

For the event identity, $W$ modulo $T^q+1$ has every coefficient equal to the parity of $c$, and $q$ is odd. For the asymptotic, $t_{c+1}/t_c=(m-c)/(m+c+1)$ decreases for $c\ge0$, and $(t_1/t_0)^q\to0$ exponentially in $q/m$. Thus the first term of each indicated parity dominates. Also $t_0\sim(\pi m)^{-1/2}$, giving $E=(1/2+o(1))q\ln m=o(n)$ and $2^{-n}=o(t_0^q)$.

The divisor common to **all** distinct collisions is exactly $\Phi_q\bmod2$. Every mask is divisible by it, and the word $\Phi_q$ against the zero word realizes that mask itself. Nevertheless the expected number of independent samples needed to eliminate the extraneous factor $T+1$ is $(1/2+o(1))(1+1/m)^q$, by (8). Its logarithm has order $E/(\ln E\ln\ln E)$. Thus the degree estimate (5) can stabilize well before every erroneous factor disappears. A deterministic computation from all reachable prefix endpoints is also possible at a specified finite prime by generating the relations between alternative representatives of each prefix endpoint. [Prefix representatives and exact relation generation](../2026-12-09/how-much-of-one-ordinary-endpoint-is-visible-at-successive-ideal-powers.md)
