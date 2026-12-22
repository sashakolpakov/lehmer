# The number of steps of long progressions in the binary sums

Let $p$ be an $n$-bit prime and $x$ have order at least $n$. Put

~~~math
   Y=\sum_{i\lt n}\{0,x^i\},\qquad S=\ln|Y|,\qquad
   D(L)=\{v\in\mathbb F_p:jv\in Y-Y\text{ for }1\le j\le L\}.
~~~

The indices of powers start at zero and $L\ge1$ is an integer. Every step of an arithmetic progression of $L+1$ terms in $Y$ belongs to $D(L)$, even when the starting point varies with the step. We give an upper bound at **every prime**. The error at a narrow entropy transition depends on the rank in its late tail. We also give a matching construction with a larger alphabet for the full bound before simplifying it to a single slope.

## The count at a narrow transition

Use the [parameters of the ordinary transition](the-rank-in-the-late-tail-of-the-ordinary-transition.md#parameters-and-conclusions). Thus $`H_j`$ is the mean entropy in bits of the binary sum on $j$ independent uniform positions sampled with replacement, given the positions. For the variable $1\le U\le n$ with $`\Pr(U>j)=H_{j+1}-H_j`$ for $`0\le j<n`$, put

~~~math
    \mathbb E e^{-U/b}=1/2,\qquad W=\mathop{\mathrm{Var}}(e^{-U/b}).
~~~

Suppose $W$ is sufficiently small and $n$ sufficiently large. We will specify one monic polynomial $G$ with $`|G(0)|=1`$, $G(x)=0\bmod p$, and degree $r\ll bW$. Let $d$ be the **sum of degrees with multiplicity** of the irreducible factors of $G$ vanishing at $x$ modulo $p$. Then

~~~math
 \boxed{\displaystyle
   \ln |D(L)|\le \big(b(\ln 2)^2-d\ln L\big)_+
                +O\big(bW\ln(2n/b)\big)
       \qquad(\ln L\le 1/W).}                                     \tag{1}
~~~

The same $G$ works throughout this range. The estimate holds more generally for $\ln L\le K\ln 2$ with $K$ defined below. In particular if $W\asymp b/n\to0$ then $S\sim b(\ln 2)^2$. Along the same sequences, at lengths with $W\ln L\to c\in(0,1]$, the fraction of $S$ lost in the log count is at least

~~~math
          \min\left(1,\frac{c}{(\ln 2)^2}\frac{d}{bW}\right)-o(1).
~~~

This is an upper bound for all possible steps in the [common-difference construction (7)](how-many-corrections-are-needed-for-simultaneous-multiples.md#exponentially-many-common-differences). That construction supplies a positive fraction of $S$ in the log count at $\ln L\asymp1/W$ for a sufficiently small implied constant. The bound here still allows that many steps. The unresolved case includes $d=o(bW)$.

## One polynomial and a finite list of slopes

At width $m$ let $`\Lambda_m`$ be the lattice of integral relations modulo $p$ on the first $m$ powers. Write

~~~math
    B_v(m)=\min_{M\subseteq\Lambda_m}
        \{\ln\det M+v(m-\mathop{\mathrm{rank}} M)\},\qquad
    u=\ln\sqrt2,\qquad B=B_u(n).
~~~

The determinant is covolume in the real span, with value one in rank zero. Write $R$ for the codimension of the greatest-rank minimizer at $u,n$. By nesting and the [rank and cost bounds (2), (11)](the-rank-in-the-late-tail-of-the-ordinary-transition.md#the-cost-and-the-full-digit-range),

~~~math
       1\le R\ll bW,\qquad B\le b(\ln2)^2+O(bW\ln(2n/b)).
                                                                    \tag{2}
~~~

Indeed the earlier rank bound uses a tied prefix at threshold $4B/n=o(1)$, so it bounds $R$ from above. Rank $n$ would cost at least $\ln p$. We use $b/n\ll W$ throughout.

Set

~~~math
       z=\sqrt{n/R},\qquad K=\lceil n/R\rceil,\qquad
       t=\ln(10Kz).
~~~

Take the first width $w\ge n$ at which the codimensions at threshold $t$ agree at $w,w+1$. Then $n\le w\le n+R$ and the minimizing lattice $M$ at $w$ consists of all integral combinations of the fitting shifts of a monic polynomial $G$ as in (1), of degree $1\le r\le R$.

In fact $`B_t(n)\le B+(t-u)R`$, and $`B_t(m+1)\le B_t(m)+t`$ by zero padding. These costs through $n+R+1$ are $o(n)$ as $W\to0$ by (2) and $R\ln(en/R)=o(n)$. Thus at small $W$ the minimizing spans are nonzero and proper. The [minimizing span argument](../2026-12-18/exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md#the-minimizing-spans) gives nesting, nonincreasing codimension, saturation in the ambient integer lattice and the consecutive-shift description at the tie. It first gives a primitive $G$ with nonzero constant term. The log shift determinant is at least $(w-r)\ln M(G)$ by Gram–Schmidt and Jensen, with $M(G)$ denoting Mahler measure. Hence $`M(G)<2`$ and both ends have modulus one. Fix the positive leading coefficient.

In fact all the factors counted by $d$ are nontorsion. The minimizer at $u,n$ embeds into $M$ and so consists of relations at each complex root of $G$. Its cost bounds the native cost there by $B=o(n)$, which bounds the negative log largest binary atom by $2B$ by the [binary atom inequality (1)](../2026-12-18/the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md). A root of unity in a marked factor would have order at least $n$ by reduction, contradicting the [high-order root-of-unity estimate](../2026-12-18/exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md#raising-the-threshold-throughout-a-longer-interval) used in the original lift.

For every monic divisor $F$ of $G$ put $`D_F(m)`$ equal to the log covolume of the lattice of fitting multiples of $F$ at width $m$, including $`D_1(m)=0`$. Define

~~~math
   E(L)=\max\left(0,\;
       \max_{\substack{F\mid G\ \mathrm{monic}\\ F(x)\ne0\bmod p}}
        \big\{D_G(w)-D_F(w)-(r-\deg F)\ln(L/z)\big\}\right).
~~~

The stronger bound is

~~~math
               \boxed{\ln |D(L)|\le E(L)+O(R)
                         \quad(1\le L\le2^K).}                    \tag{3}
~~~

The error is uniform in $L$. To get (1), note $K\gg n/(bW)$ so $K\ln2\ge1/W$ for sufficiently small $W$. Each admissible $F$ omits every copy of each factor vanishing at $x$, hence $r-\deg F\ge d$. Use $`D_G(w)\le B+2tR`$, $`D_F(w)\ge0`$ by integrality and

~~~math
       R(t+\ln z)\ll R\ln(en/R)\ll bW\ln(2n/b).
~~~

The last estimate uses monotonicity of $a\ln(en/a)$ and $W\gg b/n$.

## Keeping track of periods along a doubling chain

Use the order $\mathcal O=\mathbb Z[T]/(G)$ and the reduction $`\psi:\mathcal O\to\mathbb F_p`$ at $x$. At each width $m\ge w$ use the Euclidean quotient norm

~~~math
    \|y\|_m=\min\left\{\|c\|_2:
                    \sum_{i\lt m}c_i T^i=y\bmod G,\quad c\in\mathbb R^m\right\}
~~~

on $\mathcal O\otimes\mathbb R$. It identifies the lattice $\mathcal O$ with the projection of $\mathbb Z^m$ off the fitting shifts, so $`\ln\det_m\mathcal O=-D_G(m)`$. Here and below one obtains the projected determinant by completing a basis of the saturated kernel.

At $w$ the lattice $\Gamma=\ker\psi$ in this metric is the projection of $`\Lambda_w`$ off $M$. By optimality, $e^{-t}\Gamma$ is weakly stable, meaning every sublattice has covolume at least one. We need

~~~math
                \ln\#\{y\in\Gamma:\|y\|_w\le3\sqrt n\}
                   \ll R/K.                                        \tag{4}
~~~

Indeed the [weakly stable Gaussian estimate (2)](../2026-12-18/the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md#a-gaussian-bound-relative-to-the-integer-lattice) bounds the log sum of $`\exp(-K\|v\|^2)`$ over $e^{-t}\Gamma$ by $-r\ln(1-e^{-K/(2\pi e)})\ll r/K$. The log cost of removing the weights on the indicated ball is at most $9Kn e^{-2t}\ll R/K$.

Use one addition chain reaching $L$ in at most $2K$ additions from $1$, with all entries at most $L$, by the binary expansion. For each $v\in D(L)$ choose a signed word for each entry times $v$, of width $n$, and take its remainder in $\mathcal O$. Each has norm at most $\sqrt n$ at $w$. At an addition the sum of the two input remainders minus the output is in the ball in (4). Thus there are at most $\exp(O(R))$ possible lists of these errors. This step uses only the multiples on the chain.

On a fixed list of errors the final remainder is $L$ times the first plus a constant. Subtract the first remainder for one fixed residue with that error list from all first remainders. We now have distinct residues represented by $y\in\mathcal O$ with

~~~math
                 (L/z)\|y\|_w\le2\sqrt R .                         \tag{5}
~~~

This retains exact division by $L$ in the real coordinates after grouping by the errors.

## The volume left after division

Put $a=L/z$. At each $m\ge w$ take a greatest-rank sublattice $`N_m\subseteq\mathcal O`$ minimizing determinant in the scaled norm $`a\|\cdot\|_m`$. The zero lattice is allowed and the minimizer is saturated. Both the identity and multiplication by $T$ contract from one width to the next by zero padding. Hence

~~~math
                         N_m+TN_m\subseteq N_{m+1}.
~~~

Indeed each orthogonal quotient of $`N_m`$ has determinant at most one, whereas every positive-rank sublattice of the projection of $\mathcal O$ off $`N_{m+1}`$ has determinant strictly above one. Projecting either contracted image there gives zero by the [two contractions argument](../2026-12-21/the-distribution-of-binary-sums-in-every-ideal-at-the-determinant-crossing.md#a-single-scale-for-all-sublattices-of-the-ideal).

At some $w\le m\le w+r$ the rank is unchanged at the next width. Thus the rational span is invariant under $T$, hence an ideal of $\mathbb Q[T]/(G)$ generated by a monic divisor $F$ of $G$. This works also for repeated factors. Gauss's lemma and saturation give $`N_m=(F)`$ in $\mathcal O$, of rank $l=r-\deg F$. By the quotient map onto the order modulo $F$,

~~~math
          -\ln\det_{a\|\cdot\|_m} N_m
                = D_G(m)-D_F(m)-l\ln a.                             \tag{6}
~~~

Indeed quotienting the real norm in two stages gives exactly the minimal coefficient norm modulo $F$, and the image lattice is the entire order there.

The ball (5) remains inside the ball of radius $2\sqrt R$ at the new scale and width. If $F(x)=0\bmod p$, $`N_m`$ maps to zero. Project off this sublattice. The distinct residues give distinct projections in a weakly stable lattice, so the Gaussian estimate gives a log count $O(R)$. Otherwise the log count in the ball is at most (6) plus $O(R)$. To see this, the orthogonal projection off $`N_m`$ is weakly stable, as is the dual of $`N_m`$ in its span by the quotient determinant bound. Sum $`e^{-\pi\|v\|^2}`$ in the scaled metric by these projected fibers. The sum in each fiber is at most the centered one by Poisson summation, and the latter is the dual sum divided by the determinant. Both weakly stable sums cost $O(r)$ in the logarithm. Removing the weights adds $O(R)$.

Finally $`D_F(m)\ge D_F(w)`$ since each new shift has last coordinate one. For $G$, successive log orthogonal lengths are nonincreasing by translating the preceding predictions. Thus

~~~math
              D_G(m)-D_G(w)\le\frac{rD_G(w)}{w-r}=O(r).
~~~

This proves (3) after summing over the lists of errors.

## Realizing the same bound with more digits

There is a set $`V\subseteq\mathbb F_p`$, containing zero, with

~~~math
     \ln|V|\ge E(L)-O(R),\qquad
     \sum_i a_i V\ \subseteq\sum_{j\lt w}[-A,A]_{\mathbb Z}\,x^j
     \quad\text{whenever }\sum_i |a_i|\le L,                         \tag{7}
~~~

where $1\le L\le2^K$, $A=\lceil z+\pi e^t\rceil\ll(n/R)^{3/2}$, and $`a_i`$ are any finite list of integers. Choices from $V$ are independent. Thus (3) and (7) compare the original question to a construction with a polynomial enlargement in $n/R$ of the alphabet and at most $R$ extra sites.

For example suppose $W\ln(2n/b)\to0$. Then $B\sim S\sim b(\ln2)^2$ by the [cost bounds (3), (11)](the-rank-in-the-late-tail-of-the-ordinary-transition.md) and the [full count estimate (2)](from-the-variance-of-the-transition-to-the-full-count-of-sums.md#the-bound). For every $\ln L=o(b/R)$ we can attain $`\ln |V|\ge(1-o(1))S`$ in (7). Indeed $\ln L=o(K)$, and taking $F=1$ gives $E(L)\ge B-tR-r\ln L$ since $`B_t(w)\ge B_u(n)`$. For the latter monotonicity in width, intersect a minimizing lattice with the hyperplane on which the last coordinate is zero. Either the codimension drops, or the orthogonal quotient by this intersection has length at least one from the last integer coordinate. This longer range of lengths applies in particular if $R=o(bW)$.

To prove (7), if $E(L)=0$ use $`V=\{0\}`$. Otherwise take a maximizing $F$, let $N=(F)$ in $\mathcal O$ and identify its real span with a subspace $U$ of the orthogonal complement of the shifts of $G$ in $\mathbb R^w$. Its dimension is $l=r-\deg F$. The volume within $U$ of $U\cap[-1/2,1/2]^w$ is at least $\exp(-O(l))$. Indeed take the standard Gaussian on $U$. Each coordinate has variance $`v_i\le1`$, with $`\sum v_i=l`$. Its probability of belonging to the indicated interval is at least $`e^{-C v_i}`$, by the Gaussian tail at small variances and continuity elsewhere. The [Gaussian rectangle inequality](../2026-12-20/the-degree-saving-after-deleting-an-interval-of-a-prime-cycle.md) gives the product lower bound, and the Gaussian density is bounded above by one.

Average the lattice count in translates of that section dilated by $z/L$, using a fundamental cell of $N$. Some translate contains at least $\exp(E(L)-O(l))$ lattice points by (6) at width $w$, which is a determinant identity for every divisor. Subtract one point to obtain a set containing zero, with coordinates bounded by $z/L$. Within any one residue class, pairwise differences lie in $\Gamma$ with norm at most $2z\sqrt w/L$. This ball has at most $\exp(O(R))$ points by the same Gaussian estimate at parameter one after scaling by $e^{-t}$, since $w\le2n$ and $K\ge z$. This proves the count after taking the distinct residues for $V$.

Represent each member by one of these projected points. Every indicated combination then has a projected representative of sup norm at most $z$ and belongs to $\mathcal O$. Take any integral coefficient lift. Its difference from the projected representative lies in the real span of $M$. Every orthogonal quotient of $M$ of rank $j$ has determinant at most $e^{tj}$ by optimality. The [central section covering (4)](../2026-12-21/covering-the-whole-relation-lattice-at-every-fixed-algebraic-unit.md#the-dual-bound-and-the-central-section-of-a-cube) therefore covers this real span modulo $M$ at sup radius $\pi e^t$. The covering argument there uses only this quotient bound. Subtract a member of $M$ from the integral lift to prove (7).

## The original binary alphabet at a fixed unit

The degree charge can be attained by binary words with a common starting point, at sufficiently long widths for each individual small unit. Let $\beta$ be a fixed nontorsion algebraic unit of degree $`d_0`$, with $H=\ln M(\beta)\le1/400$, and let $x$ be any reduction at an $n$-bit prime. For all sufficiently large $n$ depending on $\beta$, uniformly in $L\ge1$,

~~~math
   \ln|D(L)|=(S-d_0\ln L)_++O_\beta(1).                            \tag{8}
~~~

The lower bound is attained by a set $V$ of steps with $`y+\sum_i a_i V\subseteq Y`$ for every integer list with $`\sum_i|a_i|\le L`$, with the same $y$ for all lists.

Here is the proof. Set $O=\mathbb Z[\beta]$, let $s$ count the neutral conjugates with multiplicity, and use the real embedding space with one plane per complex pair. Write $`C_n`$ for the symmetric box of vectors with absolute value at each embedding $\sigma$ at most

~~~math
 c_\sigma=\begin{cases}
     |\sigma\beta|^n & |\sigma\beta|>1,
     \\ n & |\sigma\beta|=1,
     \\ 1 & |\sigma\beta|<1 .
 \end{cases}
~~~

Its volume is comparable to $`T_n=e^{nH}n^s`$. Every native signed word is in $`O\cap C_\beta C_n`$ by geometric summation. Every nonzero element of $O$ in any fixed multiple of $`C_n`$ has absolute norm at most $`O_\beta(T_n)<p`$ for sufficiently large $n$ and so reduces to a nonzero element. This gives injectivity on the signed words as distinct readings. It also gives the order hypothesis by applying the bound to $\beta^i-1$ for $`1\le i<n`$.

For each $v\in D(L)$ lift the signed readings for $v,2v,\ldots,Lv$ and compare each consecutive pair using the lift of $v$. Every such three-term equality lifts exactly by the norm bound, with no dependence on $L$. Thus the lift of $v$ lies in $`(C_\beta/L) C_n`$. There are at most $`O_\beta(1+T_n/L^{d_0})`$ order points in that box. Indeed after dividing the coordinates by $`c_\sigma`$, the points are separated in maximum norm by $`T_n^{-1/d_0}`$ by the nonzero integer norm of a difference. Packing gives the bound, and gives $`S\le\ln T_n+O_\beta(1)`$ as well.

For the lower bound, put $`h_n=\frac12\sum_{i<n}\beta^i`$. Every order point of $`h_n+c C_n`$ belongs to the native binary set, for some $c>0$ depending on $\beta$. Apply the [central box with neutral conjugates](../2026-12-19/every-compatible-order-point-and-ideal-class-at-a-fixed-binary-cardinality.md) or the [hyperbolic central box (1)](../2026-12-20/thickness-and-full-density-for-hyperbolic-units.md#statements). Their cardinality condition is satisfied for each point by taking an integer near $n/2$ in its required class modulo $(\beta-1)O$, since $O/(\beta-1)O$ is finite and generated additively by one.

There is some $`y\in O\cap(h_n+(c/2)C_n)`$ for all large $n$. In fact the scaled lattice obtained by dividing the coordinates by $`c_\sigma`$ has covolume $`\asymp_\beta 1/T_n`$ and shortest nonzero length $`\gg T_n^{-1/d_0}`$. Minkowski's second theorem therefore gives $`d_0`$ independent vectors of length $`O_\beta(T_n^{-1/d_0})`$. Rounding in this basis of a sublattice suffices. Now take $V$ to be the reductions of $`O\cap(c/(2L))C_n`$. There are at least $`\gg_\beta\max(1,T_n/L^{d_0})`$ of them by averaging translates of half this box over a lattice cell, taking differences from one point and retaining zero. Reduction preserves distinctness. Every indicated sum added to the reduction of $y$ lies in $Y$ by the central box. At $L=1$ this proves $`S=\ln T_n+O_\beta(1)`$, completing (8).

Consequently even the common starting point and independent choices in the progression construction allow the full degree slope in this fixed-unit regime. The dependence of the required starting width on $\beta$ leaves the uniform growth problem open.
