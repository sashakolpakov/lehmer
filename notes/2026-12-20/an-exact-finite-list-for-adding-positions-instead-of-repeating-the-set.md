# An exact finite list for adding positions instead of repeating the set

Let $p$ be an odd prime of bit length $n=\lceil\log_2p\rceil$ and take any $x\in\mathbb F_p^\times$. Write $S_m$ for the set of distinct subset sums of $1,x,\ldots,x^{m-1}$, including zero. Write $qS_m$ for its sum with itself $q$ times. This allows every digit between zero and $q$.

Fix an integer $L\ge68$, put $m=Ln$, and compare two ways of making the set larger. Append $t$ new positions or allow $q$ copies of each old position. The inequality in question is

~~~math
                         |S_{m+t}|\le |q S_m|.                         \tag{1}
~~~

## The exact list at a fixed logarithmic extension

Take any positive integers $q=q(n)\to\infty$ with $\ln q=o(n)$, any fixed positive rational $u$ and $t=\lceil u\log_2 q\rceil$. Form the list $\mathcal P(L,u)$ of monic irreducible nontorsion unit polynomials $P$ satisfying

~~~math
             \boxed{\displaystyle
                 \frac{\deg P}{u}<\log_2 M(P)<\frac1L .}              \tag{2}
~~~

Only degrees strictly below $u/L$ occur. This is a finite calculation since the coefficients of $P$ of degree $d$ are bounded by $2\binom di$ at position $i$, and both comparisons can be made on algebraic numbers by clearing denominators.

**Theorem.** For every sufficiently large bit length, at every prime of that length, the multipliers violating (1) are **exactly** the roots modulo $p$ of the polynomials in (2). The starting length may depend on $L,u$ and the sequence $q$. In particular the mean number of violations per prime tends to the integer $|\mathcal P(L,u)|$.

Each individual list is finite. Proving all of them empty for one $L$ requires a bound as $u$ increases. The positive gap remains open.

## A sharp degree bound before testing individual polynomials

Let $q\to\infty$, $L\ge68$ and $t\ge1$ with $\ln(t+1)=o(\ln q)$. A violation gives a monic irreducible nontorsion unit polynomial $P$ with $P(x)=0\bmod p$ such that

~~~math
       \boxed{\displaystyle
         \log_2 M(P)<\frac1L,\qquad
         \deg P\le(1+o(1))\frac{t\,\log_2 M(P)}{\log_2 q}
                    \le(1+o(1))\frac{t}{L\log_2 q}.}                  \tag{3}
~~~

This implication has no lower bound on $q$ in terms of $n$. We use [the character and the degree bound (3)–(5)](an-integer-decay-exponent-for-repeated-subset-sums-before-coverage.md#a-character-from-small-growth-of-an-arbitrary-set).

Indeed if the order of $x$ is at most $m$, each of the $t$ new positions can use a separate copy of the old window. Since $q\ge t+1$ eventually, this proves (1) in that case. In a violation we therefore have order greater than $m$, with

~~~math
                   |qS_m|\lt p,\qquad
          g=\log_2(|qS_m|/|S_m|)\lt t .
~~~

In the notation of the character argument $J=\lfloor q/(10^4(1+\lceil g\rceil)^2)\rfloor$ tends to infinity and $a=\lfloor(J+1)/2\rfloor$ satisfies $\ln a=\ln q-O(\ln(2t))$. That argument gives $P$ as above with $d=\deg P\le D\le t/(\log_2 a-1)$, log measure $h<(\ln2)/L$ and a width $w$ with $m-w\le D$ and $w\ge m/2$. If $\beta$ is a root of $P$, write $U_j$ for its set of binary readings in $\mathbb Z[\beta]$. The exact lift and dilation give

~~~math
                    a^D|U_w|\le |qS_m|< |S_{m+t}|\le |U_{m+t}|.
~~~

The [uniform binary estimate (6)](an-integer-decay-exponent-for-repeated-subset-sums-before-coverage.md#uniform-binary-counts-at-the-measure-cutoff) applies since $w\ge D\ge d$. Each factor $\min(j,1/r_\gamma)$ there increases by a ratio at most $(m+t)/w$ between the two widths. Consequently

~~~math
 \begin{aligned}
             D\ln a
              &\le (t+D)h+d\ln((m+t)/w)+O(d\ln(2d)),
             \\ D\big(\ln q-O(\ln(2t))\big)&\le t h .
 \end{aligned}                                                        \tag{4}
~~~

The second line uses $d\le D\le t$, $h<1$ and $(m+t)/w\le2(1+t)$. This proves (3).

## Equality with the list

For fixed $L,u$, (3) confines all violations to reductions of a fixed finite collection of monic irreducible nontorsion unit polynomials with $d\le 2u/L+1$ and $h<(\ln2)/L$. It includes (2). We compare both sets of readings at every root modulo $p$ of each polynomial in the larger collection.

Any nonzero difference of the corresponding words has absolute norm bounded above by

~~~math
                (q(m+t))^d e^{(m+t)h}<2^{n-1}\lt p
~~~

eventually, because $Lh<\ln2$ and $\ln q=o(n)$. Thus both counts transfer exactly. The nonzero norms of $\beta^i-1$ for $1\le i\le m$ are at most $2^d e^{mh}<p$, so these roots have order greater than $m$ eventually. By the same uniform estimate for $U_{m+t}$ and $qU_m$,

~~~math
             \ln\frac{|S_{m+t}|}{|qS_m|}
             =\left(\frac{u h}{\ln2}-d\right)\ln q+O(d\ln(2d))         \tag{5}
~~~

whenever transfer holds and $t\le m$. The coefficient cannot vanish. The number $M(P)$ is an algebraic unit since it is, up to sign, the product of the roots outside the unit circle, including both members of complex pairs. A positive rational value of $\log_2 M(P)$ would make an integral power of this unit a positive power of two. This is impossible. The sign in (5) gives (2), uniformly by finiteness.

Distinct polynomials in this fixed list have disjoint roots modulo all sufficiently large primes by their nonzero resultants. Outside finitely many primes each polynomial's root count equals the number of degree-one prime ideals over that prime in the field generated by a root. The fixed-field prime ideal theorem gives mean one over primes of each bit length, since prime ideals of higher residue degree contribute $O_P(2^{n/2})$ to the count up to $2^n$. This proves the mean assertion.

## An unbounded cutoff with an exact list

For $q\to\infty$ the description of the exceptional multipliers by (2) holds simultaneously for

~~~math
           q\le m,\qquad L\ge68,\qquad
           1\le u\le 32\log_2(\ln\ln q),\qquad u\in\mathbb Z .
~~~

Here $t=\lceil u\log_2 q\rceil$. We allow $L$ to vary. For $L>2u$ both sets are empty for large $q$ by (3) and (2). Otherwise it suffices by (3) to consider $d\le (1+o(1))u/L$ and $h<(\ln2)/L$. This includes every possible violation and every member of (2).

Put $R=\max(L,u)$ and $`\epsilon=\exp(-C R\,2^d)`$ for a sufficiently large absolute $C$. Then

~~~math
           \ln2-Lh\ge\epsilon,\qquad |u h-d\ln2|\ge\epsilon .           \tag{6}
~~~

Indeed $\theta=M(P)$ has degree at most $2^d$, and every conjugate has modulus at most $\theta$ since the product of all moduli greater than one dominates every subset product. The algebraic integer $\theta^u-2^d$ is nonzero by the unit argument. Its other conjugates have modulus at most $\theta^u+2^d\le\exp(O(R))$. Its absolute norm is at least one. Use the same argument with $\theta^L-2$ and the mean value theorem for the exponential to obtain (6).

Since $R\le2u$ and $2^d\le(\ln\ln q)^{32/68+o(1)}$, we have $`R\,2^d=o(\ln\ln q)`$, hence $\epsilon=(\ln q)^{-o(1)}$. As $m=Ln\ge q$ and $L\le2u$, we obtain

~~~math
          d\ln(q(m+t))+(m+t)h
               \le n\ln2-n\epsilon+O((d+u)\ln m)<\ln p .
~~~

Indeed $n\epsilon\ge m(\ln m)^{-o(1)}$ under the stated restrictions. This proves transfer, and the same reasoning excludes orders through $m$. By (6) the main term in (5) dominates its error uniformly, proving the simultaneous assertion.

## A single inequality and its remaining quantifier

Fix $L\ge68$, let $q=q(n)\to\infty$ with $\ln q=o(n)$ and choose any integers $t=t(n)$ satisfying

~~~math
                t/\ln q\to\infty,\qquad 1\le t\le10^{-3}\sqrt q .
~~~

Then (1) for every multiplier at every sufficiently large prime is equivalent to

~~~math
                  M(\beta)\ge 2^{1/L}
                  \quad\text{for every nontorsion algebraic unit }\beta .
~~~

Indeed a violation forces $g<t$ as above and $J\ge8$ for large $q$, so the exact measure cutoff follows from the character argument even when $t$ is too large for (3). Conversely any fixed unit below the cutoff is detected at some fixed rational $u$ by (2). Monotonicity in $t$ then gives violations at a positive fraction of primes of each sufficiently large bit length by the fixed-field prime ideal theorem in the normal closure. Thus it suffices to test almost all primes at arbitrarily large bit lengths.

For example take $t=\lceil u\log_2 q\rceil$ with $u\to\infty$ and $\ln u=o(\ln q)$. A violation has degree $O(u/L)$ by (3). A sufficient block count for this version is

~~~math
                L\ge\left(\frac{4\ln2}{9}+o(1)\right)
                               \left(\frac{\ln u}{\ln\ln u}\right)^3 .
~~~

As in the [ordinary concatenation bound (5)](the-degree-cost-of-extra-positions-after-concatenation.md#consequence-for-every-multiplier), any fixed positive addition to the leading constant suffices by the degree-dependent measure bound. Proving (1) for one fixed $L$ at an unbounded rate is still open.

## Full coverage with a logarithmic number of copies

A different proof covers large alphabets and arbitrarily many new positions at order at least $m$. Assume $q\ge256\ln(8m)$ and $`\mathop{\mathrm{ord}}_p x\ge m`$. If $qS_m\ne\mathbb F_p$, there is a monic irreducible nontorsion unit polynomial $P$ with $P(x)=0\bmod p$ and $\ln M(P)<(\ln p)/m$. In particular the threshold $M(\beta)\ge2^{1/L}$ on nontorsion units would give $qS_m=\mathbb F_p$ at every such input.

At width $j$ let $\Lambda_j$ be the kernel of integer evaluation at $x$ modulo $p$ and take the largest-rank minimizing lattice $N_j$ in

~~~math
        B(j)=\min_{N\subseteq\Lambda_j}
                    \big(\ln\det N+(j-\mathop{\mathrm{rank}}N)\lambda\big),
        \qquad
        \lambda=\ln\frac{q+1}{128\ln(8m)} .
~~~

Determinants are covolumes in the real spans. Write $`k_j=j-\mathop{\mathrm{rank}} N_j`$. We use the [minimizing span properties](../2026-12-18/exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md#the-minimizing-spans). In particular the shifted copies of $N_j$ lie in $N_{j+1}$. The costs are nondecreasing by restricting to zero last coordinate. The codimensions are nonincreasing once the minimizing lattice is nonzero, since the lattice and its shift increase the dimension by at least one together.

Put $b=\ln p$. The [logarithmic digit bound (1)](../2026-12-19/a-logarithmic-digit-alphabet-for-the-exact-finite-support-bound.md) with alphabet size $q+1$ gives

~~~math
                     B(m)\le\ln|q S_m|\lt b                               \tag{7}
~~~

by properness. For $m/2\le j\le m$ we have $1\le k_j<b/\lambda$. In fact a full-rank sublattice has determinant at least $p$, while any lattice has determinant at least one by its integer minors. Since $b/\lambda\le n\le m/68$, all these lattices are nonzero. There is a last $w$ in this range with $w<m$ and $k_w=k_{w+1}$. Otherwise the codimensions decrease strictly too many times. Write $D=k_w$. Each step after that pair decreases the codimension by at least one, so

~~~math
                   m-w\le D,\qquad D\le b/\lambda .                  \tag{8}
~~~

At this pair the cited minimizing span argument gives a primitive integral polynomial $F$ with positive leading coefficient, nonzero constant coefficient, $F(x)=0\bmod p$ and degree $D$. The first $w-D$ shifts of $F$ form an integer basis of $N_w$. Saturation in the ambient integer lattice follows from (7), since the saturation index divides $p$ and is bounded by the determinant.

Write $T(j)$ for the log covolume of the first $j$ coefficient shifts of $F$, with $T(0)=0$, and put $H=\ln M(F)$. The increments of $T$ are nonincreasing. In Gram–Schmidt, projecting off the preceding vectors except the first gives the previous distance by the shift isometry, and projecting off all of them can only decrease it. Every increment is at least $H$, since each residual is $F$ times a real monic polynomial and the coefficient norm is at least the Mahler measure. Now

~~~math
        (w-D)H+D\lambda\le T(w-D)+D\lambda=B(w)\lt b .
~~~

Since $w-D\ge m-2D$ this first gives $H\le b/(m-2D)<\ln2$. Hence $F$ is monic with constant coefficient $\pm1$. Since $\lambda>2H$ we get $mH<b$ strictly.

Choose an irreducible factor $P$ vanishing at $x$. If cyclotomic it would have conductor at least the order of $x$, since $P$ divides $X^r-1$ for its conductor $r$. Then the rows at $w$ would be relations on distinct roots of unity. The [cycle determinant inequality (2)](../2026-12-18/the-exact-lattice-cost-of-a-cycle-and-strict-increases-at-every-order.md#the-full-cycle) would imply $T(w-D)\ge(w-D)(\ln2)/3>b$, impossible. Thus $P$ gives the asserted log measure bound at every coefficient cap $q\ge256\ln(8m)$.

### Charging the degree at every extension up to the original width

Now specialize to $q=m$ and $1\le t\le m$. For large $m$ any violation of (1) has order greater than $m$. Indeed if the order is $r\le m$, each class of exponents modulo $r$ occurs at least $a_0=\lfloor m/r\rfloor\ge1$ times in the first window and at most $2a_0+1\le3a_0$ times in the extended one. Thus $S_{m+t}\subseteq3 S_m$ in that case.

Put $v=m+t$. The remainder modulo $F$ determines the modular reading. The integer matrix of remainders in the power basis starts with the $D$ by $D$ identity. Adding a half-open unit cube at each distinct binary remainder gives a disjoint union inside the image of $[0,2]^v$. Expand the volume of this zonotope as a sum of absolute maximal minors and apply Cauchy–Schwarz. The square root of the sum of squared minors is $\exp(T(v-D))$ by the [complementary minors identity (9)](../2026-12-19/the-joint-cost-of-power-readings-after-keeping-every-shorter-tail.md#an-upper-bound-from-the-recurrence-space). Therefore

~~~math
       \ln |S_v|\le T(v-D)+D\ln2+\tfrac12\ln\binom vD .
~~~

In a violation the right hand side exceeds $T(w-D)+D\lambda$ by (7). The nonincreasing increments of $T$ give

~~~math
 \begin{aligned}
       D\left(\lambda-\ln2-\tfrac12\ln(\mathrm e v/D)\right)
           &\lt T(v-D)-T(w-D)
           \\ &\le\frac{v-w}{w-D}T(w-D)
              \le\frac{(t+D)b}{m-2D}.
 \end{aligned}                                                       \tag{9}
~~~

The parenthesis is at least $(1/2-o(1))\ln m$ since $v\le2m$. Use $D/m\le(\ln2)/(L\lambda)$ and $b/m\le(\ln2)/L$ to absorb the term with $D$ on the right. This yields $D\le(2+o(1))t/(L\log_2 m)$, now over the entire range $1\le t\le m$.
