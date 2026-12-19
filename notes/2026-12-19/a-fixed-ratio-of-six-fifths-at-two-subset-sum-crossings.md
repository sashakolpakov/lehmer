# A fixed ratio of six fifths at two subset-sum crossings

The [two first crossings](the-abel-excess-with-one-derivative-and-the-full-sequence-of-crossings.md#two-first-crossings-suffice) on the full word differ by a vanishing fraction. We can make the difference a fixed fraction by stopping at a prefix. The choice of prefix uses only ordinary subset counts. It keeps the original prime and the original near-minimizing multiplier.

## The finite assertion

Take a prime $p$ of bit length $n=2^j$ and $y$ of order at least $n$. For $1\le v\le n$ let $B_v,C_v$ be the ordinary subset sums of the two lists

~~~math
                  y^i,\qquad y^i(1+i\,y^{3n}),\qquad 0\le i\lt v .
~~~

All counts are in the additive group of the same prime field. Put $S=\ln|B_n|$, $\rho=S/n$, and take the last prefix

~~~math
           w=\max\{1\le v\le n: \ln|B_v|\ge(5/4)v\rho\}.                \tag{1}
~~~

This exists if $\rho$ is small. The comparison uses only integers by raising the two sizes to powers $4n$ and $5v$. Put $B=B_w$, $C=C_w$, $L=\ln|B|$. For either set $X$ write

~~~math
   f_X(l)=\ln|X+2^l\cdot X|-\ln|X|,\qquad
   m(X)=\min\{1\le l\le n: f_X(l)\ge(\ln|X|)/2\}.
~~~

A dot denotes scalar multiplication.

**Theorem 1.** If uniform exponential growth fails, at the [selected near-minima](all-short-strides-at-one-near-minimum-in-the-original-prime.md#the-finite-conclusion) both crossings exist, $m(B)\to\infty$, and

~~~math
 \boxed{\displaystyle
     \frac{m(C)}{m(B)}\longrightarrow\frac65,\qquad
     \frac{\ln|C|}{L}\longrightarrow\frac{12}5,\qquad
     \frac{\ln|B_{2w}|}{L}\longrightarrow\frac95 .}                    \tag{2}
~~~

In particular $2w\le n$ eventually. More precisely, $n/j^2\le w\ll n/j$ eventually. For every fixed $M>0$, uniformly on $0\le x\le M$ with $`l=\lfloor x\,m(B)\rfloor`$,

~~~math
 \boxed{\begin{aligned}
     f_B(l)/L&=\min(x/2,1)+o(1),
     \\ f_C(l)/L&=\min(x/2,1)+\min(x/2,7/5)+o(1).
 \end{aligned}}                                                        \tag{3}
~~~

Thus the two normalized counts have a common break at $x=2$, and the weighted list has a second break at $x=14/5$. Two consequences are

~~~math
 \frac{\ln |C+2^{2m(B)}\cdot C|}{L}\to\frac{22}5,\qquad
 \frac{\ln |C+2^{2m(C)}\cdot C|}{L}\to\frac{23}5 .
~~~

In particular a fixed relative saving in **one** of these counts at all sufficiently slow near-minima would suffice. We give the precise quantifiers below.

## Locating the scale before counting

In this proof use $Q=2S-\ln |B_n+y^n\cdot B_n|$ and $T=\ln(1/\rho)$. Take the [unit lifting the selected multiplier](all-short-strides-at-one-near-minimum-in-the-original-prime.md#removing-the-collisions), with minimal polynomial $P$, degree $d$, and log measure $H$. Write $D_v(G)$ for the log covolume of the fitting shifts of a monic polynomial $G$ at width $v$, and put $E_G(b)=D_{b+\deg G}(G)-b\ln M(G)$. Write $E=E_P$. We use [the estimates (3), (6), (7)](each-additional-derivative-costs-more-than-the-previous-one.md),

~~~math
 \begin{gathered}
 H\sim\rho,\qquad \rho\gg(\ln j/j)^3,\qquad
 \frac{S}{j(\ln j)^2}\ll Q\ll \frac Sj,\qquad d\ll Q\rho^{1/3}/T,
                  \\ E(n)\asymp Q,\qquad d\ln n=o(S).
 \end{gathered}                                                        \tag{4}
~~~

Every nontorsion unit has log binary count at least $(1-o(1))S$ at width $n$ by the [native minimum and the selection](all-short-strides-at-one-near-minimum-in-the-original-prime.md#removing-the-collisions). Also all powers through $\rho^{-1}$ preserve the degree of the chosen unit.

Put $v_0=\lceil d/H\rceil=o(n)$. The [short angular lower bound (1)](../2026-12-18/ordinary-binary-growth-before-the-angular-energy-can-be-cancelled.md) gives $E(\lceil d H^{-9}\rceil)\gg d H^{-1/3}T$. By the [logarithmic width comparison (8)](../2026-12-18/a-tauberian-cutoff-for-the-angular-frequencies-of-the-gram-determinant.md#comparing-widths-with-no-accumulated-degree-error),

~~~math
                       E(v_0)\gg d H^{-1/3}T .                        \tag{5}
~~~

Indeed the two logarithms of width divided by degree are comparable, and $O(d)$ can be absorbed. Define $u$ as the first integer $v\ge v_0$ with $vH\ge 4E(v)$ and put $A=E(u)$. This crossing exists by (4) at $n$, and (5) makes it strictly later than $v_0$. By monotonicity of $E$,

~~~math
                   4A\le uH<4A+H,\qquad A\le E(n)\ll Q .              \tag{6}
~~~

For every fixed compact interval of positive $v/u$, uniformly as $j$ grows,

~~~math
          E(v)=A+o(A),\qquad d\ln(2+v/d)=o(A).                         \tag{7}
~~~

For the first use the same width comparison, whose relative error for a fixed factor change is $O(1/\ln(u/d))$ apart from the additive $O(d)$ error. For the second put $a=A/d\gg H^{-1/3}T$. Then $\ln(2+v/d)\le T+\ln a+O(1)=o(a)$. This step removes the entire contribution from the radii at the scale of interest.

For the size of the prefix, first use $Q\ll d\ln n$. Indeed the log count in width $n$ is at most $nH+d\ln(2n)$ by the [embedding bound](a-binary-count-at-the-first-doubling-of-the-relation-length.md#why-the-length-in-the-test-is-exact), and $S-nH\sim Q$ by the [support formula (6) and the comparison at double width](each-additional-derivative-costs-more-than-the-previous-one.md#extracting-the-curvature). Thus $n/d\ll j^2(\ln j)^2/\rho$ by (4), and $\ln(n/d)\ll\ln j$. The width comparison gives $A\gg Q T/\ln j$. Consequently

~~~math
                  \frac{nT}{j(\ln j)^3}\ll u\ll n/j .                  \tag{8}
~~~

## The count at the borderline for an extra factor

For fixed positive integer $r$ let $L_r(v)$ be the log number of distinct remainders of binary words of width $v$ modulo $G=P^r$ over the integers. For $v/u$ in a fixed compact subinterval of $(0,\infty)$ we claim

~~~math
 \begin{gathered}
              L_r(v)\le rvH+r^2 A+o(A),
 \\ vH\ge r^2 A-o(A)\quad\Longrightarrow\quad
              L_r(v)=rvH+r^2 A+o(A).
 \end{gathered}                                                        \tag{9}
~~~

Here and below a bound with $o(A)$ in the hypothesis applies along any sequence satisfying it. In particular $r=2$ is allowed at $v\sim u$, where the cost of a single additional nontorsion factor can be exactly as large as the predicted excess.

The [variational scaling in the multiplicity](second-differences-of-the-gram-determinant-in-root-multiplicity.md#estimating-the-change-of-the-cap) gives

~~~math
                  E_G(v-rd)=r^2 A+o(A).
~~~

Indeed after dividing the density by $r$ the cap is $v/r$. Round that cap up and down and apply (7), paying $O_r(d)$ to compare the variational objectives with determinants. The same estimate holds with $v$ shifts. The projection of the cube onto the $rd$-dimensional row space has log volume at most $\frac12\ln\binom{v}{rd}=o(A)$ by the maximal minor formula and Cauchy–Binet. The [cell bound](two-blocks-suffice-for-the-loss-at-a-single-multiplier.md#the-volume-to-be-kept) proves the upper bound in (9).

For the lower bound form the greatest-rank minimizer of log covolume plus $\ln\sqrt 2$ times ambient codimension inside the relation lattice of this remainder map. Let $F$ be its primitive gcd and $k$ the codimension. The [full gcd estimates (3)](two-blocks-suffice-for-the-loss-at-a-single-multiplier.md#the-volume-to-be-kept) and [peak bound (18)](two-blocks-suffice-for-the-loss-at-a-single-multiplier.md#the-full-coefficient-for-the-peak-and-shannon-entropy) give

~~~math
 \begin{gathered}
 F=GJ,\quad \deg F\le k\ll A/T,\qquad
 h_F=\ln M(F)\le L_r(v)/v=O(H),
            \\ E_F(v)\ll A,\qquad L_r(v)\ge v h_F+E_F(v)-o(A).
 \end{gathered}                                                        \tag{10}
~~~

Here $F$ is monic with unit constant term. As in the [joint remainder argument](a-uniform-divisor-law-for-growing-lists-of-powers.md#the-extra-factors-at-the-joint-reading), these estimates use the integer relation lattice with invertible shift in a free abelian target. Both properties hold for $P^r$. The log count per bit is $O(H)$ by the upper bound, the excess over $vh_F$ is $O(A)$, and $vh_F e^{-c/h_F}=o(A)$ in (18). The largest atom bound is a lower bound for log support.

If $J$ has a nontorsion root of degree $e$, use the minimum at the **original width** $n$ and the embedding bound on this root. Its log measure $h$ satisfies

~~~math
            (1-o(1))S\le nh+e\ln(2n),\qquad
            e\ln(2n)\ll Aj/T\ll S/T .
~~~

It follows that $h\ge(1-o(1))H$. Hence (10) gives $L_r(v)\ge rvH+vH-o(A)$, which proves (9) under the indicated condition on $vH$.

It remains to consider a cyclotomic $J$, allowing repetitions. For clarity we give the parameter check for [the joint cyclotomic comparison (7)](a-uniform-divisor-law-for-growing-lists-of-powers.md#making-the-cyclotomic-error-uniform). The [quotient estimate (7)](the-nontorsion-factors-at-a-minimum-and-their-overlap-at-every-short-power.md#estimates-for-taking-a-quotient) gives $E_J(v)\ll A$. Use the primes $q$ in $[R,4R]$ with $R=\lceil\exp(\sqrt T)\rceil$ and let $b$ be their number. The polynomials obtained by powering the roots of $G$ are $P_q^r$, where $P_q$ is irreducible of degree $d$ and log measure $qH$. They are coprime across distinct primes, and

~~~math
          E_{P_q}(2v)\le E(4qv)+dqH\ll A,\qquad E_{P_q^r}(v)\ll A
~~~

by [interleaving](all-short-strides-at-one-near-minimum-in-the-original-prime.md#the-same-bits-at-every-stride), width comparison and variational scaling.

Use the optimizing density for $G$ at $\lfloor v/2\rfloor$ shifts. Its potential error is $O(A/v)=O(H)$. The sum of its $b$ prime pushforwards has squared energy $O(bA)$, since the individual energies are $O(A)$ and the pairwise upper bounds by resultants are $O_r(dRH)$, with $bRH=o(1)$. For the pairing with $J$, the [interior layers at orders divisible by a test prime](the-cyclotomic-excess-at-a-slow-binary-minimum.md#testing-an-arbitrary-cyclotomic-part) have excess $O(A/q)$ by interleaving, since $E_J(2qv)\ll A$ by width comparison and $\ln(v/\deg J)\gg T$ if $J\ne1$. Thus the pairing is bounded below by

~~~math
      -O_r\left(A/\sqrt b+RH\deg J+dA/v\right)=-o(A).
~~~

Adding the optimizer for $J$ at the remaining shifts in the variational formula costs at most another $O(H\deg J+k)=o(A)$ apart from this pairing and nonnegative terms. Hence $E_F(v)\ge E_G(\lfloor v/2\rfloor)-o(A)=r^2 A-o(A)$. This proves (9) by (10) also in the cyclotomic case.

## The last prefix is intrinsic to the two lists

For binary words through width $n$, equality at $y$ is the same as equality modulo $P$, by $d\ln n+nH=o(n)$ and the norm test. Fix $0<\epsilon<1/2$. At $v=\lfloor (1-\epsilon)u\rfloor$, (9) gives

~~~math
          \frac{\ln|B_v|}{v\rho}\longrightarrow
                           1+\frac1{4(1-\epsilon)}>\frac54 .
~~~

For $v\ge v_+=\lceil(1+\epsilon)u\rceil$ through $n$, the cell and maximal minor bounds give

~~~math
   \frac{\ln|B_v|}{v}\le H+\frac{E(v)}v
                           +O\left(\frac{d\ln(2+v/d)}v\right).
~~~

Both ratios on the right are nonincreasing in $v$, the first by concavity of the excess and $E(0)=0$. At $v_+$ the right side divided by $\rho$ tends to $1+1/(4(1+\epsilon))<5/4$ using (7). Thus $w\sim u$. Equations (6), (8), (9) give the size bounds on $w$ and

~~~math
  L=L_1(w)=(5+o(1))A,\quad L_1(2w)=(9+o(1))A,\quad
                         L_2(w)=(12+o(1))A .                         \tag{11}
~~~

## Recovering the crossings

We give the details of how the [ideal count (8)](each-additional-derivative-costs-more-than-the-previous-one.md#counting-in-the-chain-of-ideals) and [four-digit formula (3)](the-abel-excess-with-one-derivative-and-the-full-sequence-of-crossings.md#all-the-slopes-of-the-four-digit-counts) apply at the shorter width. Only $r=1,2$ are needed. Use $L_0(v)=0$. For $w\le v\le w+rd$ and $1\le i\le r$, (7), (9) and the projection bound give the log volume of the cube image in the power basis modulo $P^i$ as

~~~math
                        L_i(w)+o(A).
~~~

Indeed (9) holds on the entire indicated interval since $wH=(4+o(1))A$. The log volume is at least $L_i(v)-id\ln2$ by the cell bound, and the upper bound is $ivH+i^2 A+o(A)$. The additional $rd$ binary positions cost only $o(A)$.

Give the lattice $\Lambda=\mathbb Z[Z]/(P^r)$ its Lewis norm at width $w$. For fixed $c\ge1$ and arbitrary $a>0$, the cited ideal count now gives

~~~math
 \ln\#\{z\in\Lambda:a\|z\|\le c\sqrt{rd}\}
       =\max_{0\le i\le r}\{L_r(w)-L_i(w)-(r-i)d\ln a\}+o(A).
~~~

In fact the log volume comparison at the $rd+1$ widths gives minus log covolume $L_r(w)-L_i(w)+o(A)$ on $P^i\Lambda$ by disintegration. A greatest-rank maximizing sublattice for the scaled metric reaches one of these ideals within $rd$ width increments by the two contractions. The ball estimate costs $O_c(rd)=o(A)$, independently of $a$.

Writing $s=d\ln2$, the log count of sums of two such binary remainders with weights $1,2^l$, minus $L_r(w)$, is therefore

~~~math
         \sum_{i=1}^r\min\{ls,L_i(w)-L_{i-1}(w)\}+o(A).                \tag{12}
~~~

Indeed the pair kernel consists of $(-2^l z,z)$, so the ball formula at $a=\sqrt{1+4^l}$ bounds every fiber by subtraction and bounds the image by packing disjoint translates at one representative per output. Changing $\ln a$ to $l\ln2$ costs $O(rd)$, and the two increments are increasing by (11). This argument takes place over the integers.

For $ls\le M' A$ with any fixed $M'$, (12) transfers to $B,C$ in the single cyclic group. In fact the [single-group encoding (6)](the-abel-excess-with-one-derivative-and-the-full-sequence-of-crossings.md#the-same-test-inside-a-single-cyclic-group) uses the full separation exponent $3n$ even on our prefix. For a difference polynomial $F$ of width $w$, put $F_1=ZF'$. The coefficient one-norm of $F+Z^{3n}F_1$ is at most $U=2n^2(1+2^l)$. Here

~~~math
              d\ln U=o(S),\qquad 4nH+d\ln U=o(n)
~~~

by (4), (6) and $A\ll Q=o(S)$. A zero at $y$ therefore gives a zero at the unit. Unless $F$ itself vanishes there, its absolute norm is at most $U^d e^{-(3n-w)H}<1$ by using the second term at contracting conjugates and the first elsewhere. This forces both $F$ and $F_1$ to vanish, equivalently $P^2\mid F$. The converse is immediate. This also identifies the binary count for $C$ with $L_2(w)$. For $B$ just the first norm test suffices.

Since $A/d\to\infty$ and $A/d=o(n)$, the steps in $ls/A$ tend to zero and every fixed compact interval is tested before $n$. From (11)–(12),

~~~math
          \frac{s\,m(B)}A\to 5/2,\qquad
          \frac{s\,m(C)}A\to 3 .
~~~

Both limiting crossings occur strictly before the first break at $ls/A=5$. Uniform approximation below and just above each crossing proves the first-hit assertion without assuming monotonicity of the finite counts. This proves (2)–(3).

## An Abel limit with a nonzero constant

For $X=B,C$ put $N=2m(X)$ and

~~~math
     \mathcal A(X)=\frac1N\sum_{l=1}^{N-1}(1-1/N)^{l-1}
                        \left(f_X(l)-\frac lN f_X(N)\right).
~~~

Then

~~~math
 \boxed{\displaystyle
   \frac{\mathcal A(B)}{L}\to0,\qquad
   \frac{\mathcal A(C)}{L}\to
           \frac{1+5/e-6e^{-5/6}}5>0.}                                \tag{13}
~~~

Indeed (3) gives zero limiting deviation from the chord on $B$. For $C$, at $t=l/N$ the limiting deviation divided by $A$ is $t-(6t-5)_+$. It is positive for $0<t<1$. Integrating against $e^{-t}$ and dividing by five proves (13). Here the part of the profile beyond the first break occupies a sixth of the interval. Omitting it would give the wrong constant.

## What remains to exclude

Write $`S_*`$ for the minimum of $S$ over eligible pairs at bit length $n$. It suffices to find constants $\eta,\delta>0$ such that at every sufficiently large $j$, for every such pair with

~~~math
    0\le S-S_*\le Q/10,\qquad
       \frac S{j(\ln j)^3}\le Q\le\frac{S\ln j}{j},\qquad
          S\le\eta n,\qquad n/j^2\le w\le n/\sqrt j ,
~~~

at least one of the following holds.

* One of $m(B),m(C)$ is absent through $n$.
* At least one of the three ratios in (2) differs from its displayed limit by $\delta$ or more.
* At least one of the normalized Abel means in (13) differs from its displayed limit by $\delta$ or more.

Indeed if growth fails, the selected near-minima eventually meet all hypotheses, and satisfy none of these alternatives. In particular it suffices to prove just one fixed exclusion, such as $|m(C)/m(B)-6/5|\ge\delta$ whenever both crossings exist. The proof gives necessary limits under failure. The exclusion is open.
